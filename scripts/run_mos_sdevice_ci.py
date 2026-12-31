"""Execute and compare the SimpleMOS and Templates/LDMOS CMD references."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile

from analyze_templates_ldmos_stage4_d5 import curve_error, ratio_error, verdict
from run_templates_ldmos_reference import FIXTURE as D5_MANIFEST, verify_fixture
from sentaurus_mesh_exporters import write_dfise
from summarize_templates_ldmos_idvd_ablation import read_curve
from vela_sdevice.plt import read_plt_document


ROOT = Path(__file__).resolve().parents[1]
SIMPLEMOS = ROOT / "reference_tcad/simplemos_sentaurus2022/ci_v2024_03"
D5 = D5_MANIFEST.parent
CONTACTS = {"source", "drain", "gate", "substrate"}


def stage_simplemos(work):
    archive = SIMPLEMOS / "simplemos-n17-grid.tar.gz"
    expected = (SIMPLEMOS / "fixture.sha256").read_text(encoding="ascii").strip()
    if hashlib.sha256(archive.read_bytes()).hexdigest() != expected:
        raise ValueError("SimpleMOS fixture archive SHA-256 mismatch")
    with tarfile.open(archive) as package:
        for name in ("simplemos.grd", "simplemos.dat"):
            entry = package.getmember(name)
            if not entry.isfile():
                raise ValueError(f"Expected a regular fixture file: {name}")
            with package.extractfile(entry) as source, (work / name).open("wb") as target:
                shutil.copyfileobj(source, target)
    for name in ("simplemos_des.cmd", "models.par", "reference.csv", "numerics.json"):
        shutil.copyfile(SIMPLEMOS / name, work / name)


def stage_d5_mesh(work):
    mesh = json.loads((D5 / "data/mesh.json").read_text(encoding="utf-8"))
    materials = {"Si": (0, "Silicon"), "SiO2": (1, "Oxide")}
    region_material = {row["id"]: materials[row["material"]][0] for row in mesh["regions"]}
    triangles = [
        dict(cell, dfise_id=index, material_id=region_material[cell["region_id"]])
        for index, cell in enumerate(mesh["triangles"])
    ]
    incidence = Counter()
    for cell in triangles:
        a, b, c = cell["node_ids"]
        incidence.update(tuple(sorted(edge)) for edge in ((a, b), (b, c), (c, a)))
    contacts = [dict(contact, physical_tag=contact["id"]) for contact in mesh["contacts"]
                if contact["name"] in CONTACTS]
    if {contact["name"] for contact in contacts} != CONTACTS:
        raise ValueError("Incomplete D5 terminal set")
    lines = []
    for contact in contacts:
        nodes = set(contact["node_ids"])
        edges = sorted(edge for edge, count in incidence.items() if count == 1 and nodes.issuperset(edge))
        if {node for edge in edges for node in edge} != nodes:
            raise ValueError(f"Incomplete D5 boundary for {contact['name']}")
        lines.extend({"node_ids": edge, "physical_curve_tags": [contact["physical_tag"]]} for edge in edges)
    with (D5 / "data/doping.csv").open(encoding="utf-8", newline="") as stream:
        doping = list(csv.DictReader(stream))
    ids = list(range(len(doping)))
    if [row["id"] for row in mesh["nodes"]] != ids or [int(row["node_id"]) for row in doping] != ids:
        raise ValueError("D5 geometry and doping must share global vertex numbering")
    donors = [float(row["donors_cm3"]) for row in doping]
    acceptors = [float(row["acceptors_cm3"]) for row in doping]
    fields = {"DonorConcentration": donors, "AcceptorConcentration": acceptors,
              "DopingConcentration": [n - p for n, p in zip(donors, acceptors, strict=True)]}
    write_dfise(work / "ldmos.grd", work / "ldmos.dat", {
        **mesh, "materials": [{"id": key, "name": name} for key, name in materials.values()],
        "triangles": triangles, "contacts": contacts, "interfaces": [], "lines": lines,
    }, nodal_datasets=fields)


def d5_numerics(work):
    original = json.loads((D5 / "config.json").read_text(encoding="utf-8"))
    frozen = original["solver"]
    solver = {key: frozen[key] for key in (
        "abstol", "block_absolute_convergence", "contact_boundary_reconstruction", "damping_factor",
        "reltol", "stall_residual_floor", "auger_with_generation",
    )}
    solver.update(
        state_variables="potential_density",
        primary_variable_coordinates="unit",
        population_stopping_rule="native_approx",
        population_derivative_recovery="after_protection",
        recombination_volume_policy="material_local_box",
        line_search=False,
        quasi_fermi_reference="none",
        quasi_fermi_update_limit_V=0.0,
        continuity_row_scaling={"enabled": False},
    )
    mobility = frozen["mobility"]
    solver["mobility"] = {key: mobility[key] for key in
                          ("contact_electric_field_fallback", "jacobian_field_derivatives")}
    solver["carrier_row_convergence"] = {
        key: value for key, value in frozen["carrier_row_convergence"].items()
        if key not in ("diagnostic_csv", "trace_first_iterations", "trace_every_iterations", "recovery")
    }
    return {
        "schema": "vela.sdevice_sidecar.v1",
        "high_field_gradient_discretization": "box_partial_layer",
        "sentaurus_step_control": True,
        "mesh_geometry": dict(original["mesh_geometry"],
                              poisson_permittivity_policy="cell_material",
                              cell_box_policy="average_intersection",
                              external_averagebox_couples_file=str(work / "transport_couples.csv")),
        "discretization": dict(original["discretization"], poisson_charge_volume_policy="material_local_box"),
        "sweep": {"doping_well_current": True,
                  "diagnostics": {"newton_history": {"enabled": True}},
                  "continuation": {"predictor": {"retry_from_accepted_on_failure": True,
                                                 "stabilize_population_extrapolation": True}}},
        "solver": solver,
    }


def simulate(launcher, work, cmd, plt, controls=()):
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
               VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    args = [str(launcher), "--allow-lossy", "--exit-on-failure", "--keep-intermediate",
            "--plot-final-only", "--threads", "1", "--physical-constants-profile", "sentaurus_u2022_12",
            *controls, cmd]
    log_path = work / "sd-sim.log"
    with log_path.open("wb") as log:
        result = subprocess.run(args, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-12:])
        raise RuntimeError(f"{cmd}: sd-sim exited {result.returncode} ({log_path})\n{tail}")
    manifest = json.loads((work / f"{Path(cmd).stem}_vela/run_manifest.json").read_text(encoding="utf-8"))
    stages = manifest["stages"]
    if not stages or not all(s["runner_exit_code"] == 0 and s["goal_reached"] for s in stages):
        raise ValueError(f"{cmd}: failed or incomplete stages")
    names, rows = read_plt_document((work / plt).read_text(encoding="ascii"))
    if set(names) != CONTACTS or not rows:
        raise ValueError(f"{plt}: missing curve or terminal data")
    if any(not math.isfinite(row[name]["total_current_A_per_um"]) for row in rows for name in names):
        raise ValueError(f"{plt}: non-finite terminal current")
    return rows


def match_curve(rows, reference, swept, fixed, bias):
    if len(rows) != len(reference):
        raise ValueError(f"{swept}: expected {len(reference)} points, found {len(rows)}")
    candidate = []
    for row, (target, _) in zip(rows, reference, strict=True):
        voltages = {"source": 0., "substrate": 0., swept: target, fixed: bias}
        if any(not math.isclose(row[name]["outer_voltage_V"], voltage, rel_tol=0., abs_tol=1e-11)
               for name, voltage in voltages.items()):
            raise ValueError(f"{swept}: terminal bias does not match the reference at {target:g} V")
        candidate.append((target, row["drain"]["total_current_A_per_um"]))
    return candidate


def low_current(launcher, runner, work, *, writeback=False, verify_primal=False, compensated=False):
    """Retain the drain ramp and absolute gate steps of the n17 reference."""
    reports = []
    for steps in (1, 3):
        folder = work / f"gate_{steps * 50}mV"
        folder.mkdir()
        reports.append(low_current_point(launcher, runner, folder, steps, writeback, verify_primal, compensated))
    (work / "low_current.json").write_text(json.dumps(reports, indent=2, allow_nan=False), encoding="utf-8")


def writeback_control(runner, original, contacts, verify_primal):
    """Start at the identical drain checkpoint. Change only the writeback rule."""
    from validation.audit_density_current import audit

    replay = original.parent.parent / "writeback"
    replay.mkdir()
    cfg = json.loads(original.read_text(encoding="utf-8"))
    for name in ("mesh_file", "node_doping_file", "materials_file"):
        cfg[name] = str((original.parent / cfg[name]).resolve())
    sweep = cfg["sweep"]
    sweep["initial_state_file"] = str((original.parent / sweep["initial_state_file"]).resolve())
    cfg["solver"]["population_writeback"] = "boltzmann_psi_compensated"
    deck = replay / original.name
    deck.write_text(json.dumps(cfg), encoding="utf-8")
    with (replay / "runner.log").open("wb") as log:
        subprocess.run([runner, "--config", deck.name], cwd=replay, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    return audit(runner, deck, replay / "frozen", contacts, verify_primal=verify_primal)


def check_compensated_point(point, solver, equilibrium):
    """Check the actual closure criterion and local rows on every accepted step."""
    from validation.capture_density_baseline import convergence

    status = convergence(point, solver)
    criterion = "absolute" if equilibrium else "relative"
    if (not status["accepted"] or status["reason"] != "compensated_population_residual"
            or status["carrier_row_mode"] != "enforce" or status["global_continuity_mode"] != "enforce"
            or not status["carrier_rows_passed"] or not status["global_continuity_closure_satisfied"]
            or status["carrier_row_max_ratio"] is None or not 0. <= status["carrier_row_max_ratio"] <= 1.
            or status["global_relative_qualified"] != [not equilibrium] * 2
            or any(point[f"global_{c}_continuity_closure_criterion"] != criterion
                   for c in ("electron", "hole"))):
        raise ValueError(f"Failed compensated {criterion} check at {point['bias_V']} V: {status}")
    return dict(bias_V=float(point["bias_V"]), criterion=criterion,
                violations=status["carrier_row_violations"], max_ratio=status["carrier_row_max_ratio"],
                electron_mismatch=float(point["global_electron_absolute_mismatch"]),
                hole_mismatch=float(point["global_hole_absolute_mismatch"]))


def check_simplemos_stage(cfg, stage, goal, previous_state):
    """Bind each ramp to the n17 operating point before solving it."""
    solver, sweep = cfg["solver"], cfg["sweep"]
    contact = ("source", "drain", "gate")[stage]
    stop = (0., .05, goal)[stage]
    expected = dict(source=0., drain=.05 if stage == 2 else 0., gate=0., substrate=0.)
    biases = {c["name"]: c["bias"] for c in cfg["contacts"]}
    if (len(cfg["contacts"]) != len(expected) or biases.keys() != expected.keys()
            or any(not math.isclose(biases[c], v, rel_tol=0., abs_tol=1.e-11) for c, v in expected.items())
            or sweep["contact"] != contact or sweep["start"] != 0.
            or not math.isclose(sweep["stop"], stop, rel_tol=0., abs_tol=1.e-11)
            or sweep.get("initial_state_file") != previous_state):
        raise ValueError(f"Incorrect SimpleMOS bias or state chain at stage {stage}")
    if (solver["state_variables"] != "potential_density" or solver["primary_variable_coordinates"] != "unit"
            or solver["mobility"]["model"] != "phumob_field_lombardi"):
        raise ValueError(f"Unexpected SimpleMOS transport at stage {stage}")


def replay_compensated(runner, original, goal):
    """Replay initialization and both ramps without borrowing a rounded DD state."""
    from validation.capture_density_baseline import capture

    replay = original.parent.parent / "compensated"
    replay.mkdir()
    for name in ("mesh.json", "materials.json", "doping.csv"):
        shutil.copyfile(original.parent / name, replay / name)
    previous_state = None
    trajectory = []
    for stage in range(3):
        deck = replay / f"simulation_stage{stage:02}.json"
        cfg = json.loads((original.parent / deck.name).read_text(encoding="utf-8"))
        check_simplemos_stage(cfg, stage, goal, previous_state)
        solver, sweep = cfg["solver"], cfg["sweep"]
        solver["compensated_population_state"] = True
        solver.pop("population_stopping_rule", None)
        solver.pop("population_linear_defect", None)
        # Retain the initialization thresholds. Importing the ramp's minimum
        # source scale here would hide the equilibrium row violations.
        for key in ("carrier_row_convergence", "global_continuity_closure"):
            solver[key]["mode"] = "enforce"
        previous_state = sweep["write_state_file"]
        deck.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
        with deck.with_suffix(".log").open("wb") as log:
            subprocess.run([runner, "--config", deck.name], cwd=replay,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        with (replay / cfg["output_csv"]).open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        points = [check_compensated_point(row, solver, stage < 2 and float(row["bias_V"]) == 0.)
                  for row in rows]
        if (not points or points[0]["bias_V"] != 0.
                or any(row["bias_contact"] != sweep["contact"] for row in rows)
                or not math.isclose(points[-1]["bias_V"], sweep["stop"], rel_tol=0., abs_tol=1.e-11)):
            raise ValueError(f"Incomplete compensated stage {stage}")
        trajectory.append(points)
    result = capture(runner, deck, replay / "frozen")
    status = result["convergence"]
    if (result["contact"] != "gate" or not math.isclose(result["inner_voltage_V"], goal)
            or not result["compensated"] or not status["accepted"]
            or status["reason"] != "compensated_population_residual" or not status["continuity_passed"]):
        raise ValueError(f"Unqualified compensated checkpoint at {goal} V: {status}")
    return result, trajectory, rows


def compensated_control(runner, original, contacts, goal, ports, native):
    result, trajectory, _ = replay_compensated(runner, original, goal)
    currents = {name: result["terminal_A_per_um"][name] for name in contacts}
    for name, current in currents.items():
        if not math.isclose(current, ports[name]["first_order_A_per_um"], rel_tol=0., abs_tol=1.e-6 * abs(native)):
            raise ValueError(f"Raw compensated {name} current disagrees with the linear response")
    if math.fabs(math.fsum(currents.values())) > 1.e-6 * abs(native) or currents["drain"] * native <= 0.:
        raise ValueError("Unbalanced compensated currents or incorrect drain polarity")
    return dict(raw_A_per_um=currents, convergence=result["convergence"], trajectory=trajectory,
                rhs_inf_by_block=result["rhs_inf_by_block"],
                relative_error=(currents["drain"] - native) / abs(native))


def low_current_point(launcher, runner, work, steps, writeback, verify_primal, compensated):
    from validation.audit_density_current import audit

    goal = steps / 20
    stage_simplemos(work)
    cmd = work / "simplemos_des.cmd"
    text = cmd.read_text(encoding="ascii")
    for before, after in (("InitialStep= 0.01 ", f"InitialStep= {0.025/goal:.17g} "),
                          ("MinStep= 1e-5 MaxStep= 0.05", f"MinStep= {2.5e-5/goal:.17g} MaxStep= {min(1., 0.125/goal):.17g}"),
                          ('Name="gate" Voltage= 2.5', f'Name="gate" Voltage= {goal}'),
                          ("Intervals=50", f"Intervals={steps}")):
        if text.count(before) != 1:
            raise ValueError(f"Unexpected SimpleMOS gate sweep: {before}")
        text = text.replace(before, after)
    cmd.write_text(text, encoding="ascii")
    simulate(launcher, work, cmd.name, "IdVg_simplemos.plt", ("--vela-config", "numerics.json"))
    os.environ.update(VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1", OMP_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1")
    deck = work / "simplemos_des_vela/simulation_stage02.json"
    contacts = ["source", "drain", "substrate"]
    report = audit(runner, deck, work / "frozen", contacts, verify_primal=verify_primal)
    summary = json.loads((work / "frozen/summary.json").read_text())
    if summary["contact"] != "gate" or not math.isclose(summary["inner_voltage_V"], goal):
        raise ValueError(f"Expected {goal} V gate checkpoint")
    with (work / "reference.csv").open(encoding="ascii", newline="") as stream:
        native, = [float(r["drain_A_per_um"]) for r in csv.DictReader(stream)
                   if math.isclose(float(r["gate_V"]), goal)]
    ports = report["contacts"]
    estimate = ports["drain"]["first_order_A_per_um"]
    # The regular 2% full-scale gate cannot resolve a femtoamp signal.
    # Apply 2% locally to the diagnostic only. The raw curve is tested separately.
    if steps == 1 and not math.isclose(estimate, native, rel_tol=0.02):
        raise ValueError(f"Unexpected first-order drain current {estimate} vs {native}")
    if abs(math.fsum(port["first_order_A_per_um"] for port in ports.values())) > 1e-6*abs(native):
        raise ValueError("Unbalanced first-order port estimates")
    comparison = {}
    for key in ("raw", "operator", "first_order"):
        value = ports["drain"][key + "_A_per_um"]
        comparison[key] = dict(current_A_per_um=value, relative_error=(value-native)/abs(native),
                               same_sign=value*native > 0)
    controls = {}
    if compensated:
        controls["compensated"] = compensated_control(runner, deck, contacts, goal, ports, native)
    if writeback:
        trial = writeback_control(runner, deck, contacts, verify_primal)
        candidate = trial["contacts"]["drain"]
        if candidate["raw_A_per_um"] * native <= 0.:
            raise ValueError("Writeback control failed to recover the drain polarity")
        for name in contacts:
            if not math.isclose(trial["contacts"][name]["first_order_A_per_um"],
                                ports[name]["first_order_A_per_um"], rel_tol=1e-8):
                raise ValueError(f"Writeback changed the first-order estimate at {name}")
        controls["writeback"] = dict(drain=candidate, convergence=trial["convergence"])
    return dict(**controls, gate_V=goal, reference_A_per_um=native, drain=comparison,
                convergence=report["convergence"], estimate_gate_applied=steps == 1,
                selected_contact_sums_A_per_um=report["selected_contact_sums_A_per_um"])


def full_gate_curve(points, reference):
    """Match requested biases in a strict ramp, ignoring only intermediate steps."""
    if not reference or not points:
        raise ValueError("Missing SimpleMOS curve")
    scale = max(abs(i) for _, i in reference)
    records = []
    previous = -math.inf
    for point in points:
        bias = float(point["bias_V"])
        currents = [float(point[f"contact_{name}_total_A_per_um"])
                    for name in ("drain", "source", "substrate", "gate")]
        if (point["bias_contact"] != "gate" or not math.isfinite(bias) or bias <= previous
                or not all(map(math.isfinite, currents)) or currents[0] <= 0.):
            raise ValueError(f"Invalid gate sweep or drain polarity at {bias} V")
        previous = bias
        imbalance = abs(math.fsum(currents)) / currents[0]
        if imbalance > 1.e-6:
            raise ValueError(f"Terminal current imbalance at {bias} V")
        if records and math.isclose(bias, records[-1]["gate_V"], rel_tol=0., abs_tol=1.e-11):
            raise ValueError(f"Duplicate gate target near {bias} V")
        if len(records) == len(reference):
            raise ValueError("Unexpected point after the last gate target")
        target, native = reference[len(records)]
        if math.isclose(bias, target, rel_tol=0., abs_tol=1.e-11):
            if not math.isfinite(native) or native <= 0.:
                raise ValueError(f"Invalid reference at {target} V")
            records.append(dict(gate_V=target, native_A_per_um=native, drain_A_per_um=currents[0],
                                relative_error=currents[0] / native - 1., imbalance=imbalance))
        elif bias > target:
            raise ValueError(f"Skipped gate target {target} V")
    if len(records) != len(reference):
        raise ValueError("Incomplete gate sweep")
    maximum = max(abs(r["drain_A_per_um"] - r["native_A_per_um"]) for r in records) / scale
    endpoint = abs(records[-1]["relative_error"])
    if max(maximum, endpoint) > .02:
        raise ValueError("Compensated SimpleMOS curve exceeds the 2% full-scale or endpoint gate")
    return dict(points=records, accepted_steps=len(points), max_full_scale_current_error=maximum,
                endpoint_relative_error=endpoint)


def full_gate_control(runner, work, reference):
    original = work / "simplemos_des_vela/simulation_stage02.json"
    result, trajectory, rows = replay_compensated(runner, original, 2.5)
    curve = full_gate_curve(rows, reference)
    currents = {c: float(rows[-1][f"contact_{c}_total_A_per_um"])
                for c in ("source", "drain", "gate", "substrate")}
    if currents != result["terminal_A_per_um"]:
        raise ValueError("Terminal currents differ from the frozen endpoint")
    curve.update(trajectory=trajectory, rhs_inf_by_block=result["rhs_inf_by_block"])
    (work / "compensated_curve.json").write_text(
        json.dumps(curve, indent=2, allow_nan=False), encoding="utf-8")


def simplemos(launcher, work, *, full_bias_runner=None):
    stage_simplemos(work)
    with (work / "reference.csv").open(encoding="ascii", newline="") as stream:
        reference = [(float(row["gate_V"]), float(row["drain_A_per_um"])) for row in csv.DictReader(stream)]
    if len(reference) != 51 or not all(math.isclose(v, i * 0.05, abs_tol=1e-12)
                                       for i, (v, _) in enumerate(reference)):
        raise ValueError("SimpleMOS fixture must include the 51 requested gate biases")
    rows = simulate(launcher, work, "simplemos_des.cmd", "IdVg_simplemos.plt",
                    ("--vela-config", "numerics.json"))
    candidate = match_curve(rows, reference, "gate", "drain", 0.05)
    scale = max(abs(i) for _, i in reference)
    maximum = max(abs(ib - ia) / scale for (_, ia), (_, ib) in zip(reference, candidate, strict=True))
    endpoint = abs(candidate[-1][1] / reference[-1][1] - 1)
    report = {
        "points": 51,
        "max_full_scale_current_error": maximum,
        "endpoint_relative_error": endpoint,
        "opposite_current_sign_gate_V": [
            vg for (vg, native), (_, measured) in zip(reference, candidate, strict=True)
            if native * measured < 0
        ],
    }
    (work / "comparison.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    if max(maximum, endpoint) > 0.02:
        raise ValueError(f"SimpleMOS current error exceeds 2%: {report}")
    if full_bias_runner:
        os.environ.update(VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1",
                          OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        full_gate_control(full_bias_runner, work, reference)
    return report


def d5(launcher, work):
    verify_fixture()
    stage_d5_mesh(work)
    reference, candidate, metrics = {}, {}, {}
    kcl = []
    failures = {}
    template = (D5 / "sdevice_idvd.cmd.in").read_text(encoding="ascii")

    def run_branch(gate):
        key = f"Vg{gate}"
        dest = work / key
        dest.mkdir()
        for name in ("ldmos.grd", "ldmos.dat"):
            shutil.copyfile(work / name, dest / name)
        shutil.copyfile(D5 / "sdevice_models.par", dest / "models.par")
        shutil.copyfile(D5 / "data/transport_couples.csv", dest / "transport_couples.csv")
        (dest / "numerics.json").write_text(json.dumps(d5_numerics(dest), indent=2), encoding="utf-8")
        (dest / "idvd_des.cmd").write_text(template.replace("@GATE_V@", str(gate)), encoding="ascii")
        return simulate(launcher, dest, "idvd_des.cmd", "curve_idvd.plt", ("--vela-config", "numerics.json"))

    # The two cold starts use separate input, state, log and plot directories.
    with ThreadPoolExecutor(max_workers=2) as pool:
        branches = {gate: pool.submit(run_branch, gate) for gate in (4, 8)}
    for gate, branch in branches.items():
        key = f"Vg{gate}"
        reference[key] = read_curve(D5 / "reference_curves" / f"vg{gate}.csv")
        try:
            rows = branch.result()
        except RuntimeError as error:
            failures[key] = str(error)
            continue
        candidate[key] = match_curve(rows, reference[key], "drain", "gate", gate)
        # The existing D5 scorer compares magnitudes, so confirm the sign here.
        if any(vd > 0 and expected * current <= 0
               for (vd, expected), (_, current) in zip(reference[key], candidate[key], strict=True)):
            failures[key] = "drain current sign differs from the reference at a nonzero bias"
            continue
        metrics[key] = curve_error(reference[key], candidate[key])
        for row in rows:
            currents = [row[name]["total_current_A_per_um"] for name in sorted(CONTACTS)]
            kcl.append(100 * abs(math.fsum(currents)) / max(1e-30, *map(abs, currents)))
    report_path = work / "comparison.json"
    if failures:
        metrics["failed_sweeps"] = failures
        report_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
        raise RuntimeError("\n".join(f"{gate}: {error}" for gate, error in failures.items()))
    metrics["gate_ratio_error_percent"] = ratio_error(reference, candidate)
    metrics["max_normalized_kcl_percent"] = max(kcl)
    metrics["verdict"] = verdict(metrics, "final")
    report_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    if metrics["verdict"]["status"] != "pass":
        raise ValueError(f"Templates/LDMOS D5 comparison failed: {metrics['verdict']}")
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("simplemos", "templates-ldmos"))
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--full-bias-runner", type=Path,
                        help="Replay all SimpleMOS gate targets with strict compensated density Newton")
    parser.add_argument("--low-current-runner", type=Path)
    parser.add_argument("--compensated-control", action="store_true",
                        help="Replay the full density ramp with compensated state and enforce physical closure")
    parser.add_argument("--writeback-control", action="store_true",
                        help="Replay only the gate ramp with compensated Boltzmann potential writeback")
    parser.add_argument("--verify-primal", action="store_true", help="Also check with SciPy SuperLU")
    args = parser.parse_args()
    if (args.compensated_control or args.writeback_control or args.verify_primal) and not args.low_current_runner:
        parser.error("Current controls require --low-current-runner")
    if args.full_bias_runner and (args.case != "simplemos" or args.low_current_runner):
        parser.error("--full-bias-runner requires a separate SimpleMOS run")
    if args.low_current_runner and args.case != "simplemos":
        parser.error("--low-current-runner requires simplemos")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"{args.case}-", dir=output))
    print(f"sd-sim comparison artifacts: {work}", flush=True)
    if args.low_current_runner:
        low_current(args.launcher.resolve(strict=True), args.low_current_runner.resolve(strict=True), work,
                    writeback=args.writeback_control, verify_primal=args.verify_primal,
                    compensated=args.compensated_control)
        return
    if args.full_bias_runner:
        simplemos(args.launcher.resolve(strict=True), work, full_bias_runner=args.full_bias_runner.resolve(strict=True))
        return
    func = simplemos if args.case == "simplemos" else d5
    func(args.launcher.resolve(strict=True), work)


if __name__ == "__main__":
    main()
