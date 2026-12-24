"""Opt-in sd-sim CTest recorder. See tests/regression/README.md."""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from vela_sdevice.current_plot import requests


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def measurement_identity(directory):
    """Bind the requested spatial measurements and the actual published report."""
    ir = directory / "execution_ir.json"
    report = directory / "current_plot.json"
    return {"version": 1, "requests": requests(read(ir)) if ir.is_file() else [],
            "sha256": digest(report) if report.is_file() else None}


def capture(work, destination, backend, *, environment=None):
    manifest = read(work / "run_manifest.json")
    plan = read(work / "stage_plan.json")
    target = Path(tempfile.mkdtemp(prefix=work.name + "-", dir=destination))
    for name in ("solve_resolution.json", "output_index.json", "current_plot.json"):
        if (work / name).is_file():
            shutil.copyfile(work / name, target / name)
    for name in ("run_manifest.json", "stage_plan.json", "decisions.json", "mesh_qualification.json"):
        shutil.copyfile(work / name, target / name)
    for name in ("mesh.json", "materials.json", "doping.csv", "execution_ir.json",
                 "physics_resolution.json", "math_resolution.json", "slot_ialmob_binding.json",
                 "sti_ialmob_binding.json"):
        if (work / name).is_file():
            shutil.copyfile(work / name, target / name)
    result = {
        "inputs": {k: v["sha256"] for k, v in manifest["input_files"].items()
                   if isinstance(v, dict) and "sha256" in v},
        "profile": (manifest.get("configuration") or {}).get("profile"),
        "constants": manifest["physical_constants_profile"],
        "linear_solver_override": backend,
        "current_plot": measurement_identity(target),
        "exit_code": manifest["exit_code"],
        "stages": [],
    }
    if environment is not None:
        # The runner receives its OMP/BLAS thread counts from the stage plan.
        # A one-thread MKL call can still use different threading layers.
        controls = ("VELA_LINEAR_THREADS", "MKL_THREADING_LAYER", "MKL_CBWR",
                    "MKL_DYNAMIC", "OMP_DYNAMIC")
        settings = {key: environment.get(key) for key in controls}
        settings["stage_threads"] = plan.get("threads")
        (target / "numerical_environment.json").write_text(
            json.dumps(settings, indent=2, sort_keys=True), encoding="utf-8")
    for runtime in manifest["stages"]:
        entry = plan["stages"][runtime["index"]]
        deck = work / entry["deck"]
        curve = work / entry["csv"]
        config = read(deck)
        solver = config["solver"]
        row = {key: runtime[key] for key in ("index", "runner_exit_code", "goal_reached",
               "accepted_points", "reached_voltages_V", "stop_criterion_reached",
               "reported_arithmetic_precision") if key in runtime}
        row.update(kind=entry["kind"], deck_sha256=digest(deck),
                   geometry=config.get("mesh_geometry"), solver=solver)
        shutil.copyfile(deck, target / deck.name)
        state = entry.get("output_state")
        if state and (work / state).is_file():
            shutil.copyfile(work / state, target / Path(state).name)
        if curve.exists():
            shutil.copyfile(curve, target / curve.name)
            row["curve_sha256"] = digest(curve)
            with curve.open(encoding="utf-8-sig", newline="") as stream:
                row["columns"] = csv.DictReader(stream).fieldnames
        result["stages"].append(row)
    final = work.parent / plan["outputs"]["final_vtu"]
    if final.is_file():
        shutil.copyfile(final, target / "final.vtu")
        result["field_sha256"] = digest(final)
    for path in work.glob("stage*.csv"):
        if not (target / path.name).exists():
            shutil.copyfile(path, target / path.name)
    (target / "baseline.json").write_text(json.dumps(result, indent=2, sort_keys=True), encoding="utf-8")


def record(argv):
    # CTest runs the ordinary archive and solver. Only retain their intermediate outputs.
    env = os.environ.copy()
    env.pop("VELA_SDEVICE_PYZ", None)
    archive = env["VELA_BASELINE_ARCHIVE"]
    command = [sys.executable, archive, *argv]
    if "--check" in argv:
        return subprocess.call(command, env=env)
    cmd, = [Path(arg).resolve() for arg in argv if arg.lower().endswith(".cmd") and Path(arg).is_file()]
    if "--keep-intermediate" not in argv:
        command.append("--keep-intermediate")
    code = subprocess.call(command, env=env)
    work = cmd.with_name(cmd.stem + "_vela")
    if not code or ((work / "run_manifest.json").exists() and (work / "stage_plan.json").exists()):
        destination = Path(env["VELA_BASELINE_DIR"]) / env["VELA_BASELINE_CASE"]
        destination.mkdir(exist_ok=True, parents=True)
        capture(work, destination, env.get("VELA_LINEAR_SOLVER"), environment=env)
    return code


if __name__ == "__main__":
    sys.exit(record(sys.argv[1:]))
