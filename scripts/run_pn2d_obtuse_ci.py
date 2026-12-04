#!/usr/bin/env python3
"""Run the qualified obtuse PN2D controls through the normal sd-sim entry point."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from create_obtuse_dfise_probe import replace_vertex
from run_pn2d_ci import ARCHIVE, campaign, field_snapshot_arguments, stage_inputs
import sdevice_acceptance as acceptance
from sdevice_regression_outputs import require_final_tdr


def checksum(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def frontend(launcher, work, deck, env, *, expected_exit, check=False, tdr_format=None, snapshots=()):
    command = [str(launcher), "--threads", "1", "--exit-on-failure", "--plot-final-only", "--keep-intermediate"]
    if check:
        command.append("--check")
    if tdr_format:
        command.extend(("--tdr-format", tdr_format))
    command.extend((*snapshots, deck))
    log = work / "frontend.log"
    with log.open("wb") as stream:
        result = subprocess.run(command, cwd=work, env=env, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode != expected_exit:
        raise ValueError(f"Expected sd-sim exit {expected_exit}, got {result.returncode}. See {log}")
    return work / (Path(deck).stem + "_vela")


def run(args):
    fixture = ARCHIVE.parent
    reference = acceptance.read_json(fixture / "pn2d-obtuse-reference.json")
    shape = reference["meshes"][args.case]
    curve = fixture / "pn2d-obtuse-currents.csv"
    if checksum(curve) != reference["current_reference_sha256"]:
        raise ValueError("PN2D obtuse reference-current checksum mismatch")
    with curve.open(encoding="ascii", newline="") as stream:
        native = [{"bias_V": float(row["bias_V"]), "I": float(row[args.case])}
                  for row in csv.DictReader(stream)]
    targets = [round(-i * .05, 9) for i in range(401)]
    if [row["bias_V"] for row in native] != targets[1:]:
        raise ValueError("PN2D obtuse reference must cover -0.05 through -20 V at 0.05 V steps")

    args.output.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=args.case + "-", dir=args.output.resolve()))
    baseline = work / "baseline"
    baseline.mkdir()
    deck = "pn2d_bv_sdevice.cmd"
    stage_inputs(args.reference / "base" / "bv", baseline, deck, None, None, None)
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(args.launcher.parent),
               VELA_LINEAR_SOLVER=args.linear_solver, VELA_LINEAR_THREADS="1", OMP_NUM_THREADS="1")
    inputs = work / "obtuse"
    inputs.mkdir()
    for name in (deck, "models.par", "pn2d_msh.dat"):
        shutil.copyfile(baseline / name, inputs / name)
    mesh, original = replace_vertex((baseline / "pn2d_msh.grd").read_text(encoding="ascii"),
                                    shape["original_vertex_id"], *shape["new_um"])
    grid = inputs / "pn2d_msh.grd"
    grid.write_text(mesh, encoding="ascii")
    if list(original) != shape["old_um"] or checksum(grid) != shape["grid_sha256_lf"]:
        raise ValueError("The perturbed GRD differs from the native reference mesh")

    unqualified = work / "unqualified"
    shutil.copytree(inputs, unqualified)
    x, y = shape["new_um"]
    changed, _ = replace_vertex(mesh, shape["original_vertex_id"], x + 1e-8, y)
    (unqualified / grid.name).write_text(changed, encoding="ascii")
    rejected = frontend(args.launcher, unqualified, deck, env, expected_exit=4, check=True)
    failure = acceptance.read_json(rejected / "fail_report.json")
    if failure["message_id"] != "E407" or "qualified CMD/GRD/DAT/PAR set" not in failure["message"]:
        raise ValueError("The modified mesh must fail the PN2D input qualification gate")

    run = frontend(args.launcher, inputs, deck, env, expected_exit=0, tdr_format=args.tdr_format,
                   snapshots=field_snapshot_arguments("bv", None, None))
    qualification = acceptance.read_json(run / "mesh_qualification.json")
    if qualification["angles"]["obtuse_element_count"] != shape["obtuse_triangles"]:
        raise ValueError("The mesh no longer has the pinned obtuse triangle count")

    manifest = acceptance.read_json(run / "run_manifest.json")
    if manifest.get("pn2d_obtuse_qualification") != args.case or not all(
            s["goal_reached"] and s["runner_exit_code"] == 0 for s in manifest["stages"]):
        raise ValueError("The qualified mesh did not complete the production stage chain")
    plan = acceptance.read_json(run / "stage_plan.json")["stages"]
    if [stage["kind"] for stage in plan] != ["equilibrium", "sweep"]:
        raise ValueError("The PN2D reference requires the two qualified BV stages")
    for stage in plan:
        cfg = acceptance.read_json(run / stage["deck"])
        if (cfg["mesh_geometry"] != {"node_volume_policy": "mixed_voronoi", "require_non_obtuse": False,
                                    "edge_coupling_policy": "assembled_delaunay_fallback"}
                or not cfg["solver"]["compensated_population_state"]
                or cfg["solver"]["impact_ionization"]["current_approximation"] != "element_edge_sg_gss_laux"):
            raise ValueError("The solver did not use the qualified assembled-edge bundle")

    candidate = acceptance.raw_rows([run / plan[-1]["csv"]], "Anode")
    exact = {round(row["bias_V"], 9): row["I"] for row in candidate}
    if any(bias not in exact for bias in targets) or len(candidate) != len(exact):
        raise ValueError("The solver did not report a unique accepted result at each required bias")
    worst = max(abs(exact[row["bias_V"]] / row["I"] - 1) for row in native)
    contract = acceptance.read_json(acceptance.CONTRACT)
    limits = contract["cases"]["pn2d_bv"]
    current = acceptance.curve_metrics(native, candidate, limits, contract)
    knee = acceptance.breakdown_knee_metrics(native, candidate, limits["breakdown_check"])
    passed = worst <= .01 and current["status"] == knee["status"] == "pass"
    result = {
        "passed": passed, "qualified_mesh": args.case, "unqualified_guard": "E407",
        "matched_nonzero_bias_count": len(native),
        "max_relative_current_error": worst, "max_allowed_relative_current_error": .01,
        "curve": current, "knee": knee,
    }
    if args.tdr_format:
        result["tdr_output"] = require_final_tdr(manifest)
    campaign.write_json(work / "result.json", result)
    print(f"PN2D {args.case}: maximum relative current error {worst:.4%}. Report: {work / 'result.json'}")
    return 0 if passed else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("obtuse_delaunay", "obtuse_non_delaunay"))
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--launcher", type=lambda path: Path(path).resolve(strict=True), required=True)
    parser.add_argument("--linear-solver", choices=("sparselu", "umfpack"), default="sparselu")
    parser.add_argument("--tdr-format", choices=("hdf5",))
    raise SystemExit(run(parser.parse_args()))
