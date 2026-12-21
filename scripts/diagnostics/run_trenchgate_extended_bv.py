"""Reproduce the 300 K pp59 TrenchGate BVDS extended80 restart sequence."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess

import h5py
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vela_sdevice.trenchgate_bv import (
    bind_materials, literals, pp59_reference_length_um, prepare, restore_process_coordinates,
    verify_archive,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("runner", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--low-only", action="store_true", help="finish at 1 V")
    parser.add_argument("--profile", choices=("trenchgate_nmos_bv_v1", "trenchgate_nmos_bv_v2"),
                        default="trenchgate_nmos_bv_v1")
    parser.add_argument("--process-xy-cm", type=Path,
                        help="full-precision XY pairs (cm) from the process mesh, one per line")
    args = parser.parse_args()
    if args.process_xy_cm and args.profile != "trenchgate_nmos_bv_v2":
        parser.error("--process-xy-cm requires the v2 profile")
    runner = args.runner.resolve(strict=True)
    deck = json.loads(args.input.read_text())
    out = args.out
    out.mkdir(parents=True)
    for key in ("mesh_file", "node_doping_file", "materials_file"):
        src = args.input.parent / deck[key]
        deck[key] = src.name
        if key == "mesh_file" and args.process_xy_cm:
            mesh = json.loads(src.read_text())
            restore_process_coordinates(mesh, args.process_xy_cm)
            (out / src.name).write_text(json.dumps(mesh))
        elif key == "materials_file":
            materials = json.loads(src.read_text())
            bind_materials(materials)
            (out / src.name).write_text(json.dumps(materials, indent=2))
        else:
            shutil.copyfile(src, out / src.name)
    stages = [("equilibrium", None, 0, 0), ("millivolt", "equilibrium", 0, .001),
              ("replay", "equilibrium", 0, .001), ("zero", "millivolt", .001, 0),
              ("volt", "millivolt", .001, 1),
              ("bv", "volt", 1, deck["sweep"]["stop"])]
    if args.low_only:
        stages.pop()
    elif stages[-1][3] <= 1:
        raise ValueError("the input deck must specify the full BVDS stop voltage")
    for name, previous, start, stop in stages:
        cfg = prepare(deck, name, previous, start, stop, args.profile)
        path = out / (name + ".json")
        path.write_text(json.dumps(cfg, indent=2))
        print("starting", name, flush=True)
        log = out / (name + ".stdout")
        with log.open("w") as stream:
            proc = subprocess.run([runner, "--config", path.name], cwd=out,
                                  env=dict(os.environ, VELA_LINEAR_SOLVER="sparse_lu"),
                                  stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode:
            raise RuntimeError(log.read_text()[-1500:])
        result = json.loads(log.read_text().splitlines()[-1])
        if not result["converged"]:
            raise RuntimeError(name + " did not converge")
        summary = result["accepted_extended80_state"]
        verify_archive(out, runner, summary)
        print(name, summary, flush=True)
        if name == "bv":
            threshold = cfg["sweep"]["breakdown"]["current_abs_A_per_um"]
            if abs(float(summary["currents_A_per_um"]["drain"])) < threshold:
                raise RuntimeError("sweep ended below the breakdown threshold")
        if name != "bv" and float(summary["outer_voltage_V"]) != stop:
            raise RuntimeError("checkpoint missed at " + name)
        if name == "replay":
            with h5py.File(out / "millivolt.h5") as a, h5py.File(out / "replay.h5") as b:
                x, y = a["state_words"][...], b["state_words"][...]
                if x.shape != y.shape or x.tobytes() != y.tobytes():
                    raise RuntimeError("restart changed archived state bits")
            for suffix in (".csv", ".csv.precision.jsonl"):
                if (out / ("millivolt" + suffix)).read_bytes() != (out / (name + suffix)).read_bytes():
                    raise RuntimeError("non-reproducible restart " + suffix)


if __name__ == "__main__":
    main()
