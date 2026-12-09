"""Run the TrenchGateIGBT BVoff or IV CMD with its pinned DF-ISE inputs."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

from vela_sdevice.plt import read_plt_document


FIXTURE = (Path(__file__).resolve().parents[1]
           / "reference_tcad/trenchgate_igbt_sentaurus2024/ci_v2024_03/trenchgate-igbt-dfise-v1.tar.gz")
FIXTURE_SHA256 = "57c6ae4c2e68b837de06deb419a3d48b4e37dfe204ff3a84672cb1b671634a97"


def stage_inputs(case, work):
    if hashlib.sha256(FIXTURE.read_bytes()).hexdigest() != FIXTURE_SHA256:
        raise ValueError("TrenchGateIGBT fixture SHA-256 mismatch")
    cmd = f"{case}_des.cmd"
    with tarfile.open(FIXTURE) as archive:
        for name in (cmd, "control.par", "igbt.grd", "igbt.dat"):
            member = archive.getmember(name)
            if not member.isfile():
                raise ValueError(f"Expected a regular fixture file: {name}")
            with archive.extractfile(member) as source:
                (work / name).write_bytes(source.read())
    return cmd


def rows(work, filename):
    contacts, samples = read_plt_document((work / filename).read_text(encoding="ascii"))
    if set(contacts) != {"collector", "emitter", "gate"} or not samples:
        raise ValueError(f"{filename}: expected three IGBT terminals and current samples")
    return samples


def check_iv(work, stages):
    if len(stages) != 9 or not all(stage["goal_reached"] for stage in stages):
        raise ValueError("IV did not complete all nine stages")
    specifications = (
        ("IcVg_iv_des.plt", 41, "gate", 8.0, "collector", 8.0, 1.33620407583525e-4),
        ("IcVc_iv_des.plt", 81, "collector", 15.0, "gate", 8.0, 1.35704158420555e-4),
    )
    for name, count, swept, stop, fixed, bias, reference in specifications:
        curve = rows(work, name)
        if len(curve) != count:
            raise ValueError(f"{name}: expected {count} sampling points, got {len(curve)}")
        for index, row in enumerate(curve):
            if not (math.isclose(row[swept]["outer_voltage_V"], stop*index/(count-1), abs_tol=1e-9)
                    and math.isclose(row[fixed]["outer_voltage_V"], bias, abs_tol=1e-9)):
                raise ValueError(f"{name}: wrong terminal bias at output point {index}")
        # This CMD publishes absolute current with 1e5 um AreaFactor.
        terminal = curve[-1]["collector"]["total_current_A_per_um"] / 1e5
        if not math.isclose(terminal, reference, rel_tol=5e-3):
            raise ValueError(f"{name}: terminal current {terminal:.8g} A/um differs from {reference:.8g} A/um")


def check_bv(work, stages):
    if len(stages) != 2 or not stages[0]["goal_reached"]:
        raise ValueError("BVoff did not complete zero bias and the breakdown sweep")
    curve = rows(work, "BV_control.plt")
    threshold = 1e-9
    crossings = [index for index, row in enumerate(curve)
                 if abs(row["collector"]["total_current_A_per_um"]) >= threshold]
    if crossings != [len(curve)-1] or len(curve) <= 1:
        raise ValueError("BVoff must stop at the first accepted point reaching 1e-9 A/um")
    terminal = curve[-1]["collector"]
    if not math.isclose(terminal["inner_voltage_V"], 546.277145, abs_tol=2.0, rel_tol=0):
        raise ValueError(f"BVoff collector inner voltage {terminal['inner_voltage_V']:.7g} V outside the reference window")
    if terminal["outer_voltage_V"] <= terminal["inner_voltage_V"]:
        raise ValueError("BVoff collector load line has the wrong voltage drop sign")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("bv", "iv"))
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"igbt-{args.case}-", dir=out))
    print(f"TrenchGateIGBT artifacts: {work}", flush=True)
    cmd = stage_inputs(args.case, work)
    launcher = args.launcher.resolve(strict=True)
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent),
               VELA_LINEAR_SOLVER="umfpack", VELA_LINEAR_THREADS="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    command = [str(launcher), "--allow-lossy", "--exit-on-failure", "--keep-intermediate",
               "--plot-final-only", "--threads", "1", "--physical-constants-profile",
               "sentaurus_u2022_12", cmd]
    log_path = work / "sd-sim.log"
    with log_path.open("wb") as log:
        result = subprocess.run(command, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        print("\n".join(log_path.read_text(errors="replace").splitlines()[-25:]))
        raise SystemExit(result.returncode)
    manifest = json.loads((work / f"{Path(cmd).stem}_vela/run_manifest.json").read_text())
    stages = manifest["stages"]
    if manifest["exit_code"] != 0 or any(stage["runner_exit_code"] != 0 for stage in stages):
        raise ValueError("TrenchGateIGBT returned an unsuccessful stage")
    (check_bv if args.case == "bv" else check_iv)(work, stages)


if __name__ == "__main__":
    main()
