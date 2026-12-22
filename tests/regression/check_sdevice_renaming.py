"""Check full sd-sim fixtures under consistent CMD, PAR, region and terminal renaming."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from run_reference_u2022_ci import (CASES, REFERENCE_ROOT, numerics_arguments, stage_inputs,
                                    stage_transportmodels_inputs, verify_inputs)
from run_trenchgate_igbt_ci import stage_inputs as stage_igbt
from vela_sdevice.cmd_parser.lexer import decode_bytes, sha256_of_text
from vela_sdevice.vtu import read_numeric_array

CASES_TO_CHECK = ("bjt_m0", "bjtcurrentbc", "transportmodels_idvd", "igbt_iv", "igbt_bv")


def prepare(case, root):
    if case.startswith("igbt_"):
        root.mkdir()
        cmd = root / stage_igbt(case.split("_")[1], root)
        return cmd, ("collector", "emitter", "gate"), ["--allow-lossy"]
    fixture = REFERENCE_ROOT / CASES[case] / "ci_u2022_12"
    verify_inputs(fixture)
    args = numerics_arguments(case)
    if case == "transportmodels_idvd":
        stage_transportmodels_inputs(fixture, root, "pp12_des")
        return root / "pp12_des.cmd", ("source", "drain", "gate", "substrate"), args
    mesh, par = ("bjt_msh", "bjt_m0.par") if case == "bjt_m0" else ("bjt", "models.par")
    stage_inputs(fixture, root, case + "_des", [fixture / (mesh + ext) for ext in (".grd", ".dat")],
                 parameter=par)
    if case == "bjtcurrentbc":
        args.extend(["--doping-mode", "reported"])
    return root / (case + "_des.cmd"), ("base", "emitter", "collector"), args


def rename_inputs(cmd, aliases):
    root = cmd.parent
    par, = root.glob("*.par")
    # Only change complete quoted identifiers, including DF-ISE validity lists.
    replacements = {**aliases, par.name: "parameters.par"}
    for path in root.iterdir():
        text = path.read_text(encoding="utf-8")
        text = re.sub(r'"([^"]+)"', lambda m: '"' + replacements.get(m[1], m[1]) + '"', text)
        if path == cmd:
            text = re.sub(r'(?i)(\bname\s*=\s*)(\w+)', lambda m: m[1] + aliases.get(m[2], m[2]), text)
        path.write_text(text, encoding="utf-8")
    par.rename(root / "parameters.par")
    return cmd.rename(root / "renamed.cmd")


def canonical(value, reverse):
    if isinstance(value, dict):
        return {reverse.get(k, k): canonical(v, reverse) for k, v in value.items()}
    if isinstance(value, list):
        return [canonical(v, reverse) for v in value]
    return reverse.get(value, value) if isinstance(value, str) else value


def measure(launcher, case, root, renamed, check):
    cmd, contacts, controls = prepare(case, root)
    aliases = {name: f"port_{i}" for i, name in enumerate(contacts)} if renamed else {}
    if renamed:
        if case.startswith("igbt_"):
            aliases["Silicon_1"] = "active_bulk"
        cmd = rename_inputs(cmd, aliases)
    reverse = {v: k for k, v in aliases.items()}
    args = [launcher, "--threads", "1", "--keep-intermediate", "--exit-on-failure",
            "--plot-final-only", "--physical-constants-profile", "sentaurus_u2022_12", *controls]
    if check:
        args.append("--check")
    subprocess.run([*args, cmd.name], cwd=root, check=True)
    work = root / (cmd.stem + "_vela")
    def read(name):
        return json.loads((work / name).read_bytes())

    plan = read("stage_plan.json")["stages"]
    manifest = read("run_manifest.json")
    physics = read(manifest["physics_resolution"])
    if set(physics["electrodes"]) != {aliases.get(k, k) for k in contacts} or not plan:
        raise ValueError("Electrode names did not follow input")
    result = {k: physics[k] for k in ("models", "bindings", "stages", "terminal_roles")}
    result["decks"] = []
    curves = []
    for stage in plan:
        deck = read(stage["deck"])
        metadata = deck["sweep"]["vtk_field_data"]
        if metadata.pop("CmdSHA256") != sha256_of_text(decode_bytes(cmd.read_bytes())):
            raise ValueError("VTU command fingerprint does not match its own input")
        for port, original in reverse.items():
            for suffix in ("_OuterVoltage_V", "_InnerVoltage_V"):
                if port + suffix in metadata:
                    metadata[original + suffix] = metadata.pop(port + suffix)
        result["decks"].append({k: deck[k] for k in ("contacts", "solver", "sweep")})
        if check:
            continue
        columns = ["bias_V", "iterations"]
        for contact in contacts:
            columns.extend(f"contact_{aliases.get(contact, contact)}_{carrier}_A_per_um"
                           for carrier in ("electron", "hole", "total"))
        with (work / stage["csv"]).open(newline="") as stream:
            points = [tuple(Decimal(row[key]) for key in columns)
                      for row in csv.DictReader(stream) if row["converged"] == "1"]
        if not points or not all(v.is_finite() for row in points for v in row):
            raise ValueError("Missing or non-finite accepted points")
        curves.append(points)
    if not check:
        if [s["accepted_points"] for s in manifest["stages"]] != list(map(len, curves)):
            raise ValueError("Inconsistent stage counts")
        for index, runtime in enumerate(manifest["stages"]):
            stop = runtime.get("stop_criterion_reached")
            bv_stop = case == "igbt_bv" and index == len(plan) - 1
            complete = stop == "current" if bv_stop else runtime["goal_reached"] and not stop
            if runtime["runner_exit_code"] != 0 or not complete:
                raise ValueError(f"{case} stage {index} ended before its expected goal or stop")
        result["curves"] = curves
        result["endpoints"] = [s["reached_voltages_V"] for s in manifest["stages"]]
        grid = ET.parse(root / read("output_index.json")["final_vtu"]).getroot()
        fields = {}
        piece, = grid.findall(".//Piece")
        count = int(piece.attrib["NumberOfPoints"])
        for array in piece.findall("./PointData/DataArray"):
            name = array.get("Name")
            values = read_numeric_array(array, grid)
            components = int(array.get("NumberOfComponents", "1"))
            if (not name or name in fields or count <= 0 or len(values) != count * components
                    or not all(map(math.isfinite, values))):
                raise ValueError(f"Invalid or duplicate nodal array {name}")
            fields[name] = (array.get("type"), components, hashlib.sha256(values.tobytes()).hexdigest())
        if not fields:
            raise ValueError("No final nodal arrays")
        result["fields"] = fields
    return canonical(result, reverse)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--case", choices=CASES_TO_CHECK, required=True)
    parser.add_argument("--check", action="store_true", help="Compare emitted plans only")
    args = parser.parse_args()
    launcher = args.launcher.resolve(strict=True)
    with TemporaryDirectory(prefix="sdevice-rename-") as tmp:
        before, after = [measure(launcher, args.case, Path(tmp) / name, rename, args.check)
                         for name, rename in (("original", False), ("permuted", True))]
        for key in before:
            if before[key] != after[key]:
                raise ValueError(f"{args.case} mismatch in {key}")
        print(args.case, "matched stages", len(before["stages"]), "accepted points",
              sum(map(len, before.get("curves", []))), "fields", len(before.get("fields", {})))


if __name__ == "__main__":
    main()
