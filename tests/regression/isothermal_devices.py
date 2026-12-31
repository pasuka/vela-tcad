"""Run short, generic sd-sim temperature sweeps on three device topologies."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from run_mos_sdevice_ci import stage_simplemos
from test_sdevice_orchestrator import nonlinear_junction
from vela_sdevice.materials import default_models_par_path
from vela_sdevice.plt import read_plt_document
from validation.capture_density_baseline import capture, terminal_point
from validation.audit_density_current import audit


def stage(work, case, temperature, *, intervals=40, pn_goal=0.2, refine_junction=False, element_phumob=False):
    physics = f"Physics {{ Temperature={temperature} Recombination(SRH(TempDependence) Auger) }}"
    if case == "pn":
        nonlinear_junction(work, intervals=intervals, refine_junction=refine_junction)
        grid, terminal, goal = "mesh", "anode", pn_goal
        contacts = ["anode", "cathode"]
        # Exercise a regional parameter on each side of the PN junction.
        (work / "models.par").write_text('''Region = "left" {
Scharfetter {
 taumax = 2e-8, 3e-8
 Talpha = -1, 2
}
}
Region = "right" {
ConstantMobility {
 mumax = 1000, 400
 Exponent = 2.5, 2
}
Auger {
 A = 1e-31, 2e-31
}
}
''')
    else:
        if case == "bjt":
            directory = ROOT / "reference_tcad/bjtcurrentbc_sentaurus2022/ci_u2022_12"
            for name in ("bjt.grd", "bjt.dat"):
                shutil.copyfile(directory / name, work / name)
            grid, terminal, goal = "bjt", "base", 0.4
            contacts = ["base", "collector", "emitter"]
            physics = f"Physics {{ Temperature={temperature} Fermi EffectiveIntrinsicDensity(OldSlotboom) Recombination(SRH(DopingDep TempDependence)) }}"
        else:
            stage_simplemos(work)
            # Retain the native population and interface discretization of n17.
            # The independent SRH volume requires SRH alone. The short sweep
            # uses constant mobility, outside the calibrated 300 K HFS model.
            physics = f"Physics {{ Temperature={temperature} Recombination(SRH(TempDependence)) }}"
            sidecar = work / "numerics.json"
            options = json.loads(sidecar.read_text(encoding="utf-8"))
            del options["high_field_gradient_discretization"], options["solver"]["mobility"]
            sidecar.write_text(json.dumps(options, indent=2), encoding="utf-8")
            grid, terminal, goal = "simplemos", "drain", 0.05
            contacts = ["source", "drain", "gate", "substrate"]
        shutil.copyfile(default_models_par_path(), work / "models.par")
    if element_phumob:
        # One common Si material deck isolates the carrier statistics and geometry.
        shutil.copyfile(ROOT / "reference_tcad/simplemos_sentaurus2022/ci_v2024_03/models.par",
                        work / "models.par")
        mobility = "PhuMob Enormal" if case == "mos" else "PhuMob"
        physics = physics.replace("Physics {", "Physics { Mobility(" + mobility + ")")
    electrodes = " ".join(f'{{ Name="{c}" Voltage=0 }}' if c != "gate"
                          else '{ Name="gate" Voltage=1 Barrier=0 }' for c in contacts)
    (work / "trial.cmd").write_text(f'''File {{ Grid="{grid}.grd" Parameter="models.par"
 Plot="final.tdr" Current="curve.plt" Output="trial.log" }}
Electrode {{ {electrodes} }}
{physics}
Math {{ Extrapolate RelErrControl Digits=5 Iterations=40 }}
Solve {{
 Coupled(Iterations=100) {{ Poisson }}
 Coupled {{ Poisson Electron Hole }}
 Quasistationary(InitialStep=0.1 MaxStep=0.25 MinStep=1e-6 Increment=1.4
     Goal {{ Name="{terminal}" Voltage={goal} }}) {{ Coupled {{ Poisson Electron Hole }} }}
}}
''')
    return terminal, goal, set(contacts)


def check_checkpoint(runner, folder, final_index, case, *, element_phumob=False):
    deck = folder / f"simulation_stage{final_index:02d}.json"
    frozen = folder.parent / "frozen"
    summary = capture(runner, deck, frozen)
    if summary["compensated"] != (element_phumob or case in ("pn", "bjt")):
        raise ValueError("Unexpected frozen Newton coordinates")
    if case != "pn":
        return summary

    # The equilibrium archive has the same mesh and node count. It must
    # still be rejected at the end of the forward-bias ramp.
    probe = json.loads((frozen / "probe.json").read_text(encoding="utf-8"))
    # Same bias and state, but a different printed current must also fail.
    cfg = json.loads(deck.read_text(encoding="utf-8"))
    with (folder / cfg["output_csv"]).open(newline="", encoding="utf-8") as stream:
        rows = list(csv.reader(stream))
    col = rows[0].index("current_total_A_per_um")
    rows[-1][col] = str(float(rows[-1][col]) + 1)
    with (frozen / "wrong.csv").open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerows(rows)
    _, wrong_hash = terminal_point(frozen / "wrong.csv", cfg["sweep"])
    wrong = dict(probe, expected_terminal_row_sha256=wrong_hash, linear_system_output_dir="wrong_row")
    (frozen / "wrong_row.json").write_text(json.dumps(wrong), encoding="utf-8")
    result = subprocess.run([runner, "--config", "wrong_row.json"], cwd=frozen,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if not result.returncode or "Terminal row does not match" not in result.stdout or (frozen / "wrong_row").exists():
        raise ValueError(f"Unexpected cross-table probe result: {result.stdout}")

    probe["state_file"] = str((folder / "stage00_state.h5").resolve())
    probe["linear_system_output_dir"] = "mismatch"
    (frozen / "wrong_stage.json").write_text(json.dumps(probe), encoding="utf-8")
    result = subprocess.run([runner, "--config", "wrong_stage.json"], cwd=frozen,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if not result.returncode or "does not match accepted contact biases" not in result.stdout:
        raise ValueError(f"Unexpected cross-stage probe result: {result.stdout}")
    return summary


def compare_response(runner, output, final_index, contacts, env, verify_primal, control):
    """Replay the same generated device with ordinary density coordinates.

    The original compensated sweep and its physical gates are the control.
    Never reuse its initial state or any of its output files in the replay.
    """
    trial = output.parent / "ordinary"
    trial.mkdir()
    for name in ("mesh.json", "materials.json", "doping.csv"):
        shutil.copyfile(output / name, trial / name)
    for i in range(final_index + 1):
        filename = f"simulation_stage{i:02d}.json"
        cfg = json.loads((output / filename).read_text(encoding="utf-8"))
        solver = cfg["solver"]
        if solver["compensated_population_state"] is not True:
            raise ValueError("Expected a compensated control")
        solver["compensated_population_state"] = False
        if i:
            solver.update(population_stopping_rule="native_approx", population_linear_defect="eft",
                          line_search=False)
            for gate in ("carrier_row_convergence", "global_continuity_closure"):
                solver[gate]["mode"] = "report"
        deck = trial / filename
        deck.write_text(json.dumps(cfg), encoding="utf-8")
        with deck.with_suffix(".log").open("wb") as log:
            subprocess.run([runner, "--config", filename], cwd=trial, env=env, check=True,
                           stdout=log, stderr=subprocess.STDOUT)

    # Use the checkpoint-bound table from capture, including away from 300 K.
    if (not control["compensated"] or control["convergence"]["continuity_passed"] is not True
            or control["convergence"]["reason"] != "compensated_population_residual"):
        raise ValueError("Unqualified control for terminal response")
    result = audit(runner, deck, trial / "response", sorted(contacts), verify_primal=verify_primal)
    ports = {}
    for name, port in result["contacts"].items():
        ref = control["terminal_A_per_um"][name]
        estimate = port["first_order_A_per_um"]
        # Each selected bias has a nonzero signal. Check every terminal on
        # its own scale, including the weakest minority-carrier current.
        if not math.isfinite(ref) or ref == 0 or abs(estimate/ref - 1.) > 1e-8:
            raise ValueError(f"{name}: first-order estimate {estimate} vs compensated {ref}")
        ports[name] = dict(port, control_A_per_um=ref)
    return dict(convergence=result["convergence"], ports=ports,
                primal_backward_error=result.get("primal_componentwise_backward_error"))


def run(launcher, root, case, temp, *, intervals=40, pn_goal=0.2, refine_junction=False,
        response=False, verify_primal=False, element_phumob=False):
    work = Path(tempfile.mkdtemp(dir=root, prefix=f"{case}-{temp}-"))
    print(work, flush=True)
    terminal, goal, contacts = stage(
        work, case, temp, intervals=intervals, pn_goal=pn_goal, refine_junction=refine_junction,
        element_phumob=element_phumob)
    if element_phumob or case in ("pn", "bjt"):
        # Keep CMD/PAR physics and the existing continuity gates. The legacy
        # operator otherwise inherits contact QF references on warm starts.
        controls = {"state_variables": "potential_density", "primary_variable_coordinates": "unit",
                    "quasi_fermi_reference": "none", "quasi_fermi_update_limit_V": 0.,
                    "compensated_population_state": True,
                    "continuity_row_scaling": {"enabled": False}}
        if case == "bjt":
            # Integral Fermi SG for the compensated population operator.
            controls["carrier_statistics"] = {"sg_formulation": "effective_potential"}
        sidecar = {"schema": "vela.sdevice_sidecar.v1", "solver": controls}
        if element_phumob:
            sidecar["mesh_geometry"] = dict(poisson_permittivity_policy="cell_material",
                                            cell_box_policy="delaunay_transfer")
            controls.update(mobility={"edge_averaging": "element_box_phumob"},
                            region_resolved_interface_assembly={"transport_edge_geometry": "element_box"},
                            carrier_row_convergence={"mode": "enforce"},
                            global_continuity_closure=dict(mode="enforce", tolerance=.01, source_floor=1e-14))
            if case == "mos":
                controls["mobility"]["surface"] = {"discretization": "element_distance_gradient"}
        (work / "numerics.json").write_text(json.dumps(sidecar), encoding="utf-8")
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
               VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1", OMP_NUM_THREADS="1")
    with (work / "run.log").open("wb") as log:
        result = subprocess.run([str(launcher), "--exit-on-failure", "--keep-intermediate", "--plot-final-only",
                        "--threads", "1", "--physical-constants-profile", "sentaurus_u2022_12",
                        *(["--doping-mode", "reported"] if case == "bjt" else []),
                        "--vela-config", "numerics.json", "trial.cmd"],
                       env=env, cwd=work, stdout=log, stderr=subprocess.STDOUT)
    output = work / "trial_vela"
    if result.returncode:
        report = output / "fail_report.json"
        print((report if report.exists() else work / "run.log").read_text(
            encoding="utf-8", errors="replace")[-2000:])
        result.check_returncode()

    def read(name):
        return json.loads((output / name).read_text(encoding="utf-8"))

    if case == "pn":
        mesh = read("mesh.json")
        if len(mesh["nodes"]) != 2*(intervals+1) or len(mesh["triangles"]) != 2*intervals:
            raise ValueError("Unexpected PN mesh dimensions")
    stages = read("run_manifest.json")["stages"]
    if not stages or not all(s["runner_exit_code"] == 0 and s["goal_reached"] for s in stages):
        raise ValueError("Incomplete solve")
    for index in range(len(stages)):
        solver = read(f"simulation_stage{index:02d}.json")["solver"]
        if (solver.get("state_variables") != "potential_density"
                or solver.get("primary_variable_coordinates") != "unit"):
            raise ValueError(f"{case} stage {index} must use Unit population coordinates")
        if element_phumob:
            expected = "phumob_lombardi" if case == "mos" else "phumob"
            if (solver["mobility"]["model"] != expected
                    or solver["mobility"]["edge_averaging"] != "element_box_phumob"
                    or solver["carrier_statistics"]["model"] != ("fermi_dirac" if case == "bjt" else "boltzmann")
                    or (case == "bjt" and (
                        solver["carrier_statistics"]["sg_formulation"] != "effective_potential"
                        or solver["bandgap_narrowing"]["model"] != "old_slotboom"))
                    or (case == "mos" and
                        solver["mobility"]["surface"]["discretization"] != "element_distance_gradient")
                    or set(solver["recombination"]) != ({"srh", "auger"} if case == "pn" else {"srh"})):
                raise ValueError(f"Unexpected PhuMob model binding in stage {index}")
        if index or element_phumob:
            with (output / f"stage{index:02d}.csv").open() as stream:
                points = list(csv.DictReader(stream))
            if not points:
                raise ValueError(f"Empty sweep at {temp} K")
        if element_phumob or case in ("pn", "bjt"):
            if not solver.get("compensated_population_state"):
                raise ValueError("Expected compensated population Newton")
            if index or element_phumob:
                for gate in ("carrier_row_convergence", "global_continuity_closure"):
                    if solver.get(gate, {}).get("mode") != "enforce":
                        raise ValueError(f"Missing enforced {gate}")
                if any(
                    row["converged"] != "1"
                    or row["newton_convergence_reason"] != "compensated_population_residual"
                    or row["carrier_row_violations"] != "0"
                    or row["global_continuity_closure_satisfied"] != "1"
                    for row in points
                ):
                    raise ValueError(f"Unqualified concentration sweep at {temp} K")
        if index:
            for row in points:
                for name in contacts:
                    # CSV components use the signed particle-flux convention.
                    electron, hole, total = (float(row[f"contact_{name}_{key}_A_per_um"])
                                             for key in ("electron", "hole", "total"))
                    scale = max(abs(electron), abs(hole), abs(total))
                    if (not all(map(math.isfinite, (electron, hole, total)))
                            or abs(electron - hole - total) > 8 * math.ulp(scale)):
                        raise ValueError(f"Inconsistent current components for {name} at {temp} K")
    runner = launcher.with_name("vela_example_runner" + launcher.suffix)
    if element_phumob or temp == 300 or response:
        control = check_checkpoint(runner, output, len(stages) - 1, case, element_phumob=element_phumob)
        if element_phumob and not control["convergence"]["continuity_passed"]:
            raise ValueError("Missing qualified endpoint closure for PhuMob")
    si = next(m for m in read("materials.json")["materials"] if m["name"] == "Si")
    if solver["temperature_K"] != temp or si["temperature_K"] != temp:
        raise ValueError("Inconsistent temperature")
    if case == "pn" and not element_phumob:
        regions = {r["name"]: r for r in solver["region_physics"]}
        left, right = regions["left"], regions["right"]
        r = temp / 300
        if (left["srh_doping_dependence"]["electron_temperature_exponent"] != -1
                or right["srh_doping_dependence"]["electron_temperature_exponent"] != -1.5
                or left["tau_n_s"] != 2e-8 or right["tau_n_s"] != 1e-5
                or not math.isclose(left["mun_cm2_V_s"], 1417 / r**2.2, rel_tol=1e-8)
                or not math.isclose(right["mun_cm2_V_s"], 1000 / r**2.5, rel_tol=1e-8)
                or not math.isclose(right["auger_cn_cm6_per_s"], 1e-31 + r*(2.45e-31 - 2.2e-32*r), rel_tol=1e-8)):
            raise ValueError("Incorrect region or temperature binding")
    names, rows = read_plt_document((work / "curve.plt").read_text(encoding="ascii"))
    if (set(names) != contacts or not rows or not math.isclose(
            rows[-1][terminal]["outer_voltage_V"], goal, rel_tol=0., abs_tol=1.e-10)):
        raise ValueError("Missing terminal or final bias")
    if any(not math.isfinite(row[c]["total_current_A_per_um"]) for row in rows for c in names):
        raise ValueError("Invalid terminal current")
    if element_phumob:
        # These decks have unit area factor. PLT round-trips binary64 exactly,
        # so compare even the weakest port against the checkpoint-bound CSV.
        published = {c: rows[-1][c]["total_current_A_per_um"] for c in names}
        if published != control["terminal_A_per_um"]:
            raise ValueError(f"Published terminal currents differ from the frozen endpoint: {published}")
        if goal > 0 and published[terminal] <= 0:
            raise ValueError(f"Unexpected forward current polarity on {terminal}")
    currents = [rows[-1][c]["total_current_A_per_um"] for c in names]
    peak = max(map(abs, currents))
    if not peak or abs(math.fsum(currents)) > 0.01 * peak:
        raise ValueError(f"Terminal current imbalance at {temp} K: {currents}")
    comparison = {}
    if response:
        comparison["response"] = compare_response(
            runner, output, len(stages) - 1, contacts, env, verify_primal, control)
    return dict(**comparison, temperature_K=temp, imbalance=abs(math.fsum(currents)) / peak, ni_cm3=si["intrinsic_carrier_density_cm3"],
                current_A_per_um=rows[-1][terminal]["total_current_A_per_um"], bias_V=goal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["pn", "bjt", "mos"])
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--element-phumob", action="store_true",
                        help="Check 300 K compensated element PhuMob with a common Si parameter file")
    parser.add_argument("--pn-mesh-sweep", action="store_true",
                        help="Check compensated PN current on five meshes in both bias directions")
    parser.add_argument("--current-response", action="store_true",
                        help="Compare ordinary first-order terminal currents with strict PN/BJT controls")
    parser.add_argument("--verify-primal", action="store_true", help="Also check with SciPy SuperLU")
    args = parser.parse_args()
    if args.verify_primal and not args.current_response:
        parser.error("--verify-primal requires --current-response")
    if args.current_response and (args.case == "mos" or args.pn_mesh_sweep):
        parser.error("--current-response requires a PN or BJT temperature sweep")
    if args.pn_mesh_sweep and args.case != "pn":
        parser.error("--pn-mesh-sweep requires pn")
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.element_phumob:
        if args.pn_mesh_sweep or args.current_response:
            parser.error("--element-phumob is a separate 300 K control")
        result = run(args.launcher.resolve(), args.output, args.case, 300, element_phumob=True)
        (args.output / f"{args.case}_phumob.json").write_text(json.dumps(result, indent=2, allow_nan=False))
        print(result)
        return
    if args.pn_mesh_sweep:
        results = []
        for intervals in (20, 40, 80, 160, 320):
            currents = []
            for goal in (-0.2, 0.01, 0.2):
                row = run(args.launcher.resolve(), args.output, "pn", 300,
                          intervals=intervals, pn_goal=goal)
                results.append(dict(row, intervals=intervals))
                currents.append(row["current_A_per_um"])
            reverse, small, forward = currents
            if not reverse < 0 < small < forward:
                raise ValueError(f"Unexpected PN polarity or current ordering at {intervals} intervals")
        (args.output / "pn_mesh_sweep.json").write_text(json.dumps(results, indent=2))
        # Refinement need not be monotone. Compare the finest pair against
        # the coarsest at the same bias, without imposing a convergence order.
        for goal in (-0.2, 0.01, 0.2):
            values = [r["current_A_per_um"] for r in results if r["bias_V"] == goal]
            if len(values) != 5 or abs(values[-1]-values[-2]) >= abs(values[1]-values[0]):
                raise ValueError(f"PN mesh refinement did not reduce the current gap at {goal} V: {values}")
        # This is a discretization control, not an absolute physical reference.
        uniform = {(r["intervals"], r["bias_V"]): r["current_A_per_um"] for r in results}
        graded = []
        for intervals in (20, 40):
            for goal in (-0.2, 0.01, 0.2):
                row = run(args.launcher.resolve(), args.output, "pn", 300, intervals=intervals,
                          pn_goal=goal, refine_junction=True)
                target = uniform[320, goal]
                current = row["current_A_per_um"]
                if not (current*target > 0 and abs(current-target) < abs(uniform[intervals, goal]-target)):
                    raise ValueError(f"Junction grading failed at {intervals} intervals, {goal} V")
                graded.append(dict(row, intervals=intervals, reference_A_per_um=target))
        (args.output / "pn_graded.json").write_text(json.dumps(graded, indent=2))
        print(results)
        return
    if args.current_response:
        os.environ.update(VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1", OMP_NUM_THREADS="1")
        goals = (-0.2, 0.01, 0.2) if args.case == "pn" else (None,)
        results = [run(args.launcher.resolve(), args.output, args.case, temp, pn_goal=goal,
                       response=True, verify_primal=args.verify_primal)
                   for goal in goals for temp in (250, 300, 350, 400)]
        (args.output / (args.case + "_response.json")).write_text(
            json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
        return
    results = [run(args.launcher.resolve(), args.output, args.case, t) for t in (250, 300, 350, 400)]
    if not all(x["ni_cm3"] < y["ni_cm3"] for x, y in zip(results, results[1:])):
        raise ValueError("Intrinsic concentration must increase with temperature")
    if len({x["current_A_per_um"] for x in results}) != 4:
        raise ValueError("Expected a temperature-dependent terminal current")
    (args.output / (args.case + ".json")).write_text(json.dumps(results, indent=2))
    print(results)


if __name__ == "__main__":
    main()
