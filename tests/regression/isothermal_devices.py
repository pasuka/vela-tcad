"""Run short, generic sd-sim temperature sweeps on three device topologies."""
import argparse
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


def stage(work, case, temperature):
    physics = f"Physics {{ Temperature={temperature} Recombination(SRH(TempDependence) Auger) }}"
    if case == "pn":
        nonlinear_junction(work)
        grid, terminal, goal = "mesh", "anode", 0.2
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


def run(launcher, root, case, temp):
    work = Path(tempfile.mkdtemp(dir=root, prefix=f"{case}-{temp}-"))
    print(work, flush=True)
    terminal, goal, contacts = stage(work, case, temp)
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
               VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1", OMP_NUM_THREADS="1")
    with (work / "run.log").open("wb") as log:
        result = subprocess.run([str(launcher), "--exit-on-failure", "--keep-intermediate", "--plot-final-only",
                        "--threads", "1", "--physical-constants-profile", "sentaurus_u2022_12",
                        *(["--doping-mode", "reported"] if case == "bjt" else []),
                        *(["--vela-config", "numerics.json"] if case == "mos" else []), "trial.cmd"],
                       env=env, cwd=work, stdout=log, stderr=subprocess.STDOUT)
    output = work / "trial_vela"
    if result.returncode:
        report = output / "fail_report.json"
        print((report if report.exists() else work / "run.log").read_text(
            encoding="utf-8", errors="replace")[-2000:])
        result.check_returncode()

    def read(name):
        return json.loads((output / name).read_text(encoding="utf-8"))

    stages = read("run_manifest.json")["stages"]
    if not stages or not all(s["runner_exit_code"] == 0 and s["goal_reached"] for s in stages):
        raise ValueError("Incomplete solve")
    solver = read(f"simulation_stage{len(stages)-1:02d}.json")["solver"]
    si = next(m for m in read("materials.json")["materials"] if m["name"] == "Si")
    if solver["temperature_K"] != temp or si["temperature_K"] != temp:
        raise ValueError("Inconsistent temperature")
    if case == "pn":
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
    if set(names) != contacts or not rows or abs(rows[-1][terminal]["outer_voltage_V"] - goal) > 1e-10:
        raise ValueError("Missing terminal or final bias")
    if any(not math.isfinite(row[c]["total_current_A_per_um"]) for row in rows for c in names):
        raise ValueError("Invalid terminal current")
    currents = [rows[-1][c]["total_current_A_per_um"] for c in names]
    peak = max(map(abs, currents))
    if not peak or abs(math.fsum(currents)) > 0.01 * peak:
        raise ValueError(f"Terminal current imbalance at {temp} K: {currents}")
    return dict(temperature_K=temp, imbalance=abs(math.fsum(currents)) / peak, ni_cm3=si["intrinsic_carrier_density_cm3"],
                current_A_per_um=rows[-1][terminal]["total_current_A_per_um"], bias_V=goal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["pn", "bjt", "mos"])
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    results = [run(args.launcher.resolve(), args.output, args.case, t) for t in (250, 300, 350, 400)]
    if not all(x["ni_cm3"] < y["ni_cm3"] for x, y in zip(results, results[1:])):
        raise ValueError("Intrinsic concentration must increase with temperature")
    if len({x["current_A_per_um"] for x in results}) != 4:
        raise ValueError("Expected a temperature-dependent terminal current")
    (args.output / (args.case + ".json")).write_text(json.dumps(results, indent=2))
    print(results)


if __name__ == "__main__":
    main()
