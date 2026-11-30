#!/usr/bin/env python3
"""Test the production obtuse-mesh guard and a separate PN2D operator replay."""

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
from run_pn2d_ci import ARCHIVE, campaign, sdevice_arguments, stage_inputs
import sdevice_acceptance as acceptance


def checksum(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def frontend(launcher, work, deck, env, *, expected_exit):
    command = [str(launcher), "--check", *sdevice_arguments(deck, compensated=True)]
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
    qualified = frontend(args.launcher, baseline, deck, env, expected_exit=0)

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

    rejected = frontend(args.launcher, inputs, deck, env, expected_exit=4)
    failure = acceptance.read_json(rejected / "fail_report.json")
    if (failure["message_id"] != "E407"
            or "requires a non-obtuse mesh" not in failure["message"]
            or list(rejected.glob("stage*.csv"))):
        raise ValueError("The compensated frontend must reject the obtuse mesh before solving")
    qualification = acceptance.read_json(rejected / "mesh_qualification.json")
    if qualification["angles"]["obtuse_element_count"] != shape["obtuse_triangles"]:
        raise ValueError("The mesh no longer has the pinned obtuse triangle count")

    for name in ("mesh.json", "doping.csv", "materials.json"):
        shutil.copyfile(rejected / name, work / name)
    plan = acceptance.read_json(qualified / "stage_plan.json")["stages"]
    if [stage["kind"] for stage in plan] != ["equilibrium", "sweep"]:
        raise ValueError("The PN2D replay requires the two qualified BV stages")
    for stage in plan:
        name = stage["deck"]
        cfg = acceptance.read_json(qualified / name)
        cfg["mesh_geometry"].update(require_non_obtuse=False, edge_coupling_policy="assembled_delaunay_fallback")
        cfg["sweep"].update(write_vtk=False, vtk_bias_points=[])
        if stage["kind"] == "sweep":
            cfg["sweep"]["required_bias_points"] = targets
        campaign.write_json(work / name, cfg)
        with (work / f"{Path(name).stem}.log").open("wb") as log:
            subprocess.run([str(args.runner), "--config", name, "--log", "off"], cwd=work, env=env,
                           stdout=log, stderr=subprocess.STDOUT, check=True)

    candidate = acceptance.raw_rows([work / plan[-1]["csv"]], "Anode")
    exact = {round(row["bias_V"], 9): row["I"] for row in candidate}
    if any(bias not in exact for bias in targets) or len(candidate) != len(exact):
        raise ValueError("The solver did not report a unique accepted result at each required bias")
    worst = max(abs(exact[row["bias_V"]] / row["I"] - 1) for row in native)
    contract = acceptance.read_json(acceptance.CONTRACT)
    limits = contract["cases"]["pn2d_bv"]
    current = acceptance.curve_metrics(native, candidate, limits, contract)
    knee = acceptance.breakdown_knee_metrics(native, candidate, limits["breakdown_check"])
    passed = worst <= .01 and current["status"] == knee["status"] == "pass"
    campaign.write_json(work / "result.json", {
        "passed": passed, "guard": "E407", "matched_nonzero_bias_count": len(native),
        "max_relative_current_error": worst, "max_allowed_relative_current_error": .01,
        "curve": current, "knee": knee,
    })
    print(f"PN2D {args.case}: maximum relative current error {worst:.4%}. Report: {work / 'result.json'}")
    return 0 if passed else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("obtuse_delaunay", "obtuse_non_delaunay"))
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--launcher", type=lambda path: Path(path).resolve(strict=True), required=True)
    parser.add_argument("--runner", type=lambda path: Path(path).resolve(strict=True), required=True)
    parser.add_argument("--linear-solver", choices=("sparselu", "umfpack"), default="sparselu")
    raise SystemExit(run(parser.parse_args()))
