"""Opt-in STI LDMOS off-state regression with bundled or external inputs."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

INPUTS = ("pp2574_des.cmd", "pp2574_des.par", "n2273_fps.tdr", "pp2574_des.vela.json",
          "ialmob_transport.json", "ialmob_clipped_candidate.json", "transport_couples.csv",
          "metal.json")
REFERENCE_V = 151.573
CURRENT = 1e-7


def require(ok, message):
    if not ok:
        raise ValueError(message)


def short_cmd(raw):
    # Keep absolute step sizes while normalizing the goal to 2 V.
    for pattern, value in [(rb"(Initialstep\s*=\s*)1e-7\b", b"0.01"),
                           (rb"(Minstep\s*=\s*)1\.0e-8\b", b"0.001"),
                           (rb"(MaxStep\s*=\s*)0\.05\b", b"1"),
                           (rb'(Goal\s*{\s*Name\s*=\s*"drain"\s+Voltage\s*=\s*)2e5\b', b"2")]:
        raw, count = re.subn(pattern, lambda m: m[1] + value, raw, flags=re.I)
        require(count == 1, f"unexpected CMD sweep: {pattern}")
    return raw


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check_input(work, case, *, drain="drain"):
    for i in (0, 1):
        deck = read_json(work / f"simulation_stage{i:02d}.json")
        solver = deck["solver"]
        require(solver["arithmetic_precision"] == "extended80" and
                solver["require_end_to_end_precision"], "precision downgrade")
    require(solver["primary_variable_coordinates"] == "unit" and
            solver["state_variables"] == "potential_density" and not solver["line_search"],
            "wrong sweep coordinates or line search")
    require(solver["extended80_stage_profile"] == "sti_population_bv_v1" and
            solver["mobility"]["model"] == "ialmob" and
            solver["impact_ionization"]["source_volume_policy"] == "clipped_element_voronoi",
            "unexpected transport or avalanche model")
    sweep = deck["sweep"]
    for key, expected in dict(stop=2 if case == "short" else 2e5, initial_step=.02,
                              min_step=.002, max_step=2 if case == "short" else 1e4,
                              growth_factor=1.5, shrink_factor=.5).items():
        require(math.isclose(sweep[key], expected), f"{key}: {sweep[key]}")
    require(sweep["external_circuit"]["resistance_ohm_um"] == 1e12 and
            sweep["breakdown"]["current_abs_A_per_um"] == CURRENT and
            sweep["breakdown"]["current_contact"] == drain, "wrong load or threshold")
    for name in ("finite_metal_layout.json", "sti_ialmob_binding.json", "doping.csv"):
        require((work / name).stat().st_size > 0, name)


def check_curve(work, case):
    manifest = read_json(work / "run_manifest.json")
    tdr = manifest["tdr_output"]
    require(tdr["geometry_scope"] == "device_partition" and
            hashlib.sha256((work.parent / "n2574_des.tdr").read_bytes()).hexdigest() == tdr["sha256"],
            "missing or stale final device TDR")
    require((work / "stage01.csv.metal.jsonl").stat().st_size > 0, "missing metal reactions")
    with (work / "stage01.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    with (work / "stage01.csv.attempts.csv").open(newline="") as stream:
        attempts = list(csv.DictReader(stream))
    require(rows and attempts, "missing accepted states or attempts")
    curve = []
    for row in rows:
        outer, inner, current, residual = (float(row[key]) for key in (
            "outer_voltage_V", "inner_voltage_V", "current_total_A_per_um", "load_line_residual_V"))
        require(all(map(math.isfinite, (outer, inner, current, residual))) and
                abs(residual) <= 1e-7 and (not curve or outer > curve[-1][0]),
                f"invalid accepted state at {outer} V")
        curve.append((outer, inner, abs(current)))
    for i in (0, 1):
        require((work / f"stage{i:02d}_state.h5").stat().st_size > 0, "missing restart")
    result = {"end": curve[-1], "attempts": len(attempts),
              "accepted": sum(r["accepted"] in ("1", "true") for r in attempts),
              "updates": sum(int(r["total_updates"]) for r in attempts)}
    result["rejections"] = len(attempts) - result["accepted"]
    require(result["accepted"] == len(curve) and math.isclose(curve[0][0], .02),
            "missing attempts or wrong first voltage")
    if case == "short":
        require(math.isclose(curve[-1][0], 2) and curve[-1][2] < CURRENT, "short sweep incomplete")
    else:
        (_, v0, i0), (_, v1, i1) = curve[-2:]
        require(i0 < CURRENT <= i1, "no current bracket")
        bv = v0 + (v1 - v0) * (CURRENT - i0) / (i1 - i0)
        result.update(bracket=curve[-2:], bv_V=bv, error_V=bv - REFERENCE_V)
        require(abs(bv - REFERENCE_V) <= .001 * REFERENCE_V, f"BV out of range: {bv}")
        events = read_json(work / "stage_plan.json")["stages"][1]["vtu_write"]["voltage_events"]
        require([e["voltage_V"] for e in events] == [40, 60, 90, 120], "wrong snapshots")
        for event in events:
            first = next(i for i, point in enumerate(curve, 1) if point[1] >= event["voltage_V"])
            snapshot = work.parent / event["file"]
            accepted = work / f"stage01_{first:06d}.vtu"
            require(snapshot.stat().st_size > 0 and snapshot.read_bytes() == accepted.read_bytes(),
                    f"incorrect first crossing for {snapshot.name}")
    return result


def check_reference(args, run):
    """Six-terminal, direct-bias PhuMob case. It has no load-line BV criterion."""
    names = ("STI_LDMOS_reference_150V.cmd", "STI_LDMOS.tdr", "metals.json",
             "sti_150v_extended.vela.json", "u2022_12_silicon_selection.diagnostic.par",
             "datexcodes.txt")
    hashes = copy_inputs(args.inputs, run, names)
    original = (run / names[0]).read_bytes()
    key = b'Grid= "STI_LDMOS.tdr"'
    require(original.count(key) == 1 and b"Parameter=" not in original, "unexpected six-port CMD")
    cmd = run / "sti_150v_extended.cmd"
    cmd.write_bytes(original.replace(key, key + b'\n   Parameter= "' + names[4].encode() + b'"'))
    run_cli(args, run, [cmd.name, "--check", "--ideal-metal", names[2], "--vela-config", names[3]])
    work = run / "sti_150v_extended_vela"
    stages = read_json(work / "stage_plan.json")["stages"]
    require(len(stages) == 12, "missing direct voltage stages")
    for stage, target in zip(stages, [0, *range(140, 151)]):
        goal = stage["electrode_voltages_goal_V"]
        require(goal == dict(drain=target, gate=0, gate2=0, source=0, substrate=0, Psub=0),
                f"wrong six-terminal goal: {goal}")
        deck = read_json(work / stage["deck"])
        require(deck["solver"]["extended80_stage_profile"] == "sti_population_bv_v1" and
                deck["solver"]["arithmetic_precision"] == "extended80" and
                "external_circuit" not in deck["sweep"], "unexpected six-terminal profile")
    print(f"Direct-bias input passed, CMD SHA256 {hashes[names[0]]}")


def copy_inputs(inputs, run, names):
    hashes = {}
    for name in names:
        path = Path(shutil.copyfile(inputs / name, run / name))
        hashes[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    (run / "inputs.json").write_text(json.dumps(hashes, indent=2))
    return hashes


def run_cli(args, run, options):
    argv = [str(args.sd_sim.resolve()), *options, "--doping-mode", "reported", "--vtu-ascii",
            "--tdr-format=hdf5"]
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_LINEAR_SOLVER="sparse_lu",
               OMP_NUM_THREADS="1")
    log_path = run / "sd-sim.log"
    with log_path.open("wb") as log:
        result = subprocess.run(argv, cwd=run, env=env, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        print(log_path.read_text(errors="replace")[-2000:], file=sys.stderr)
        for report in run.glob("*_vela/fail_report.json"):
            print(report.read_text(errors="replace")[:2000], file=sys.stderr)
        result.check_returncode()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--sd-sim", type=Path, required=True)
    parser.add_argument("--case", choices=("input", "short", "full", "reference"), required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=args.case + "-", dir=args.out.resolve()))
    print(run, flush=True)
    if args.case == "reference":
        return check_reference(args, run)
    copy_inputs(args.inputs, run, INPUTS)
    cmd = run / INPUTS[0]
    if args.case == "short":
        cmd.write_bytes(short_cmd(cmd.read_bytes()))
    argv = [cmd.name, "--vela-config", "pp2574_des.vela.json", "--finite-metal", "metal.json"]
    if args.case == "input":
        argv.append("--check")
    run_cli(args, run, argv)
    work = run / "pp2574_des_vela"
    check_input(work, args.case)
    if args.case != "input":
        summary = json.dumps(check_curve(work, args.case), indent=2)
        (run / "summary.json").write_text(summary)
        print(summary)


if __name__ == "__main__":
    main()
