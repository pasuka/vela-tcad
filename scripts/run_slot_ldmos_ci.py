"""Run an opt-in SLOT LDMOS CMD package and qualify the sd-sim sweep."""

import argparse
from array import array
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from sdevice_regression_outputs import TDR_FORMATS, require_final_tdr
from vela_sdevice.cmd_parser import parse_cmd_file
from vela_sdevice.orchestrator import executable
from vela_sdevice.output_metadata import vtu_metadata
from vela_sdevice.vtu import read_numeric_array


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def finite_number(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Non-finite sweep result: {value}")
    return result


def check_precision(precision, manifest):
    audit = manifest["arithmetic"]
    if audit["requested"] != precision:
        raise ValueError("sd-sim precision request differs from the CMD Math section")
    if precision != "extended80":
        return
    capabilities = audit["reported_capabilities"]
    if (audit["capability_check"] != "passed"
            or audit["frontend_input_check"]["status"] != "passed"
            or (capabilities["arithmetic_precision"], capabilities["radix"],
                capabilities["significand_bits"], capabilities["max_exponent"])
            != ("extended80", 2, 64, 16384)):
        raise ValueError("The runtime did not qualify the requested float80 solve")


def qualify_idsat_restart(work, drain_state, reload_state):
    for record in (drain_state, reload_state):
        archive = work / record["archive"]
        with archive.open("rb") as stream:
            if stream.read(8) != TDR_FORMATS["hdf5"][1]:
                raise ValueError(f"Expected an HDF5 restart state: {archive}")
        if sha256(archive.read_bytes()).hexdigest() != record["archive_sha256"]:
            raise ValueError(f"Accepted restart state changed: {archive}")
    if (reload_state["accepted_points"] != 1
            or any(reload_state[key] != drain_state[key] for key in
                   ("mesh_sha256", "node_count", "voltages_V", "outer_voltage_V", "currents_A_per_um"))):
        raise ValueError("IDSAT Load did not preserve the exact accepted drain endpoint")


def qualify_idsat_tdr(vtu, export, bin_dir):
    path = Path(export["path"])
    if sha256(path.read_bytes()).hexdigest() != export["sha256"]:
        raise ValueError(f"Final TDR digest differs from the run manifest: {path}")
    exporter = executable("sentaurus_import", bin_dir)
    if exporter is None:
        raise ValueError("Vela's sentaurus_import is required for IDSAT TDR readback")
    with tempfile.TemporaryDirectory(prefix="tdr-readback-", dir=path.parent) as directory:
        inventory = Path(directory) / "inventory.json"
        result = subprocess.run(
            [*exporter, "--tdr", path.name, "--field-values-json", str(inventory.relative_to(path.parent))],
            cwd=path.parent, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=120)
        if result.returncode:
            raise ValueError(f"Cannot read final TDR: {result.stderr.strip()}")
        decoded = read_json(inventory)

    metadata = vtu_metadata(vtu)
    if (metadata is None or metadata.get("Stage") != export["stage"]
            or metadata.get("PointIndex") != export["accepted_point_index"]
            or any(metadata.get(f"{name}_InnerVoltage_V") != bias
                   for name, bias in export["electrode_voltages_V"].items())):
        raise ValueError("The final VTU and TDR do not identify the same accepted bias point")
    if decoded["coordinate_unit"] != "um":
        raise ValueError("Expected micrometre coordinates in the IDSAT TDR")
    geometry = decoded["geometry"]
    regions = {region["index"]: sorted({node for triangle in region["triangles"] for node in triangle})
               for region in geometry["regions"] if region["type"] == 0}
    if len(regions) < 2 or not all(regions.values()):
        raise ValueError("Expected IDSAT material regions in the TDR")
    vtu_document = ET.parse(vtu).getroot()
    for name, unit in (("ElectrostaticPotential", "V"), ("eDensity", "cm^-3"), ("hDensity", "cm^-3")):
        element = vtu_document.find(f".//PointData/DataArray[@Name='{name}']")
        if element is None or element.get("type") != "Float64" or metadata.get(f"Unit:{name}") != unit:
            raise ValueError(f"Missing Float64 VTU field with unit {unit}: {name}")
        values = read_numeric_array(element, vtu_document)
        if len(values) != len(geometry["vertices"]) or not all(map(math.isfinite, values)):
            raise ValueError(f"Invalid VTU field data: {name}")
        if all(value == rounded for value, rounded in zip(values, array("f", values), strict=True)):
            raise ValueError(f"No IDSAT sample can distinguish Float64 field output from Float32: {name}")
        fields = [field for field in decoded["fields"] if field["name"] == name]
        if sorted(field["region"] for field in fields) != sorted(regions):
            raise ValueError(f"Missing or duplicate IDSAT TDR regions for {name}")
        for field in fields:
            nodes = regions[field["region"]]
            if ((field["unit"], field["components"], field["values"]) != (unit, 1, len(nodes))
                    or field["raw_values"] != [values[index] for index in nodes]):
                raise ValueError(f"IDSAT TDR differs from the Float64 VTU for {name} in region {field['region']}")
    print(f"IDSAT {export['format']} readback matches Float64 VTU potential and carrier densities")


def qualify(case, cmd):
    work = cmd.with_name(cmd.stem + "_vela")
    manifest = read_json(work / "run_manifest.json")
    plan = read_json(work / "stage_plan.json")
    source = parse_cmd_file(cmd)
    precision = source["math"].get("arithmetic_precision", "double")
    if manifest["check_only"] or manifest["exit_code"] != 0:
        raise ValueError("sd-sim did not complete a simulation")
    if plan["cmd"]["sha256"] != source["source"]["sha256"]:
        raise ValueError("The executed stage plan does not match the input CMD")
    check_precision(precision, manifest)
    stages = {item["index"]: item for item in manifest["stages"]}
    if len(stages) != len(manifest["stages"]) or list(stages) != [
            item["index"] for item in plan["stages"]]:
        raise ValueError("The stage plan and executed stages differ")

    contacts = ("drain", "gate") if case == "idsat" else ("gate" if case == "idvg" else "drain",)
    source_goals = {stage["index"]: stage["goal"]
                    for stage in source["stages"]
                    if stage.get("goal", {}).get("contact") in contacts
                    and "voltage_V" in stage["goal"]}
    sweeps = []
    idvd_gate = None
    for stage in plan["stages"]:
        run = stages[stage["index"]]
        if run["runner_exit_code"] != 0 or not run["accepted_points"]:
            raise ValueError(f"Stage {stage['index']} did not produce an accepted solution")
        deck = read_json(work / stage["deck"])
        solver = deck["solver"]
        if solver.get("state_variables") != "potential_density":
            raise ValueError(f"Stage {stage['index']} did not use potential and density unknowns")
        if deck.get("format_version") == 2:
            # V2 uses UnitScaling implicitly; the legacy 'scaling' key is forbidden.
            scaled = "scaling" not in deck
        else:
            scaled = deck.get("scaling", {}).get("mode") == "unit_scaling"
        if not scaled:
            raise ValueError(f"Stage {stage['index']} did not use unit scaling")
        if (solver.get("arithmetic_precision", "double") != precision
                or run["requested_arithmetic_precision"] != precision
                or run["reported_arithmetic_precision"] != precision):
            raise ValueError(f"Stage {stage['index']} did not use the CMD arithmetic precision")
        if precision == "extended80":
            state = run.get("accepted_extended80_state", {})
            if (solver.get("require_end_to_end_precision") is not True
                    or state.get("schema") != "vela.extended80-stage-state.v1"
                    or state.get("role") != "accepted"
                    or state.get("archive") != stage["output_state"]
                    or state.get("accepted_points") != run["accepted_points"]
                    or not (work / stage["output_state"]).is_file()):
                raise ValueError(f"Stage {stage['index']} did not produce a verified float80 accepted state")
        sweep = stage.get("sweep", {})
        if sweep.get("contact") not in contacts or sweep.get("mode") != "voltage":
            if not run["goal_reached"]:
                raise ValueError(f"Preparation stage {stage['index']} did not reach its goal")
            if case == "idvd" and sweep.get("contact") == "gate" and sweep.get("mode") == "voltage":
                vstart = stage["electrode_voltages_start_V"]
                vend = run["reached_voltages_V"]
                if vstart["drain"] == vend["drain"] == 0 and vend["gate"] != vstart["gate"]:
                    idvd_gate = vend["gate"]
            continue
        if case == "idvd" and not sweeps:
            start = stage["electrode_voltages_start_V"]
            if idvd_gate is None or start["gate"] != idvd_gate or start["drain"] != 0.0:
                raise ValueError("IdVd must start from the accepted zero-drain gate sweep")
        series_resistor = deck["sweep"].get("external_circuit", {}).get("mode") == "series_resistor"
        if (case == "bvds") != series_resistor:
            raise ValueError(f"Stage {stage['index']} has the wrong drain circuit for {case}")
        source_goal = source_goals.get(stage["ir_stage_index"])
        if (source_goal is None or sweep["contact"] != source_goal["contact"]
                or finite_number(sweep["stop_V"]) != source_goal["voltage_V"]):
            raise ValueError(f"Stage {stage['index']} voltage goal differs from the CMD")
        sweeps.append((stage, run, sweep))

    if not sweeps:
        raise ValueError(f"No {case} voltage sweep in {cmd.name}")
    if [stage["ir_stage_index"] for stage, _, _ in sweeps] != list(source_goals):
        raise ValueError(f"The executed {case} voltage sweeps differ from the CMD")
    if case == "idsat":
        if tuple(sweep["contact"] for _, _, sweep in sweeps) != contacts:
            raise ValueError("IDSAT requires a drain sweep followed by a gate sweep")
        (drain_stage, drain_run, _), (gate_stage, gate_run, _) = sweeps
        load = plan["stages"][drain_stage["index"] + 1]
        drain_bias = drain_run["reached_voltages_V"]["drain"]
        gate_start = gate_stage["electrode_voltages_start_V"]
        if (drain_stage["electrode_voltages_start_V"]["drain"] != 0
                or drain_stage["electrode_voltages_start_V"]["gate"] != 0
                or drain_run["reached_voltages_V"]["gate"] != 0
                or load["kind"] != "load" or load["index"] + 1 != gate_stage["index"]
                or load["input_state"] != drain_stage["output_state"]
                or gate_stage["input_state"] != load["output_state"]
                or gate_start["gate"] != 0 or gate_start["drain"] != drain_bias
                or gate_run["reached_voltages_V"]["drain"] != drain_bias):
            raise ValueError("IDSAT must save and reload the zero-gate drain endpoint before sweeping the gate")
        for stage in (load, gate_stage):
            if read_json(work / stage["deck"])["sweep"].get("initial_state_file") != stage["input_state"]:
                raise ValueError(f"IDSAT stage {stage['index']} does not load the planned state")
        if precision == "extended80":
            qualify_idsat_restart(work, drain_run["accepted_extended80_state"],
                                  stages[load["index"]]["accepted_extended80_state"])
    for stage, run, sweep in sweeps:
        contact = sweep["contact"]
        with (work / stage["csv"]).open(newline="", encoding="utf-8") as stream:
            rows = [row for row in csv.DictReader(stream) if row["converged"] == "1"]
        if len(rows) != run["accepted_points"]:
            raise ValueError(f"Stage {stage['index']} accepted-point count differs from the manifest")
        start = finite_number(sweep["start_V"])
        stop = finite_number(sweep["stop_V"])
        if start == stop:
            raise ValueError(f"Stage {stage['index']} has a zero voltage span")
        for row in rows:
            finite_number(row["inner_voltage_V"])
            finite_number(row["current_total_A_per_um"])
        end = finite_number(rows[-1]["outer_voltage_V"])
        if (end - start) * (stop - start) <= 0:
            raise ValueError(f"Stage {stage['index']} made no voltage progress")
        reached_goal = run["goal_reached"] and math.isclose(end, stop, rel_tol=1e-10, abs_tol=1e-9)
        if not reached_goal:
            current = abs(finite_number(rows[-1]["current_total_A_per_um"]))
            reached_break = (case == "bvds" and run.get("stop_criterion_reached") == "current"
                             and any(criterion["contact"] == contact
                                     and current >= finite_number(criterion["abs_val_A_per_um"])
                                     for criterion in stage.get("break", {}).get("current", [])))
            if not reached_break:
                raise ValueError(f"Stage {stage['index']} did not reach its voltage or breakdown target")
        print(f"{case} stage {stage['index']} ({precision}): "
              f"{len(rows)} accepted points, final {contact}={end:.12g} V")

    if not any(Path(name).suffix.lower() == ".plt" and (cmd.parent / name).is_file()
               for name in manifest["outputs"]):
        raise ValueError("sd-sim did not publish a current curve")
    if not (cmd.parent / plan["outputs"]["log"]).is_file():
        raise ValueError("sd-sim did not publish its runtime log")
    if not (cmd.parent / plan["outputs"]["final_vtu"]).is_file():
        raise ValueError("sd-sim did not publish its final physical fields")
    return manifest, plan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("bvds", "idvg", "idvd", "idsat"))
    parser.add_argument("--cmd", type=Path, required=True)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--default-par", type=Path)
    parser.add_argument("--slot-reference-deck", type=Path)
    parser.add_argument("--slot-dfise-grid", type=Path)
    parser.add_argument("--slot-parameter-sha256")
    parser.add_argument("--slot-poly-parameters", nargs=2)
    parser.add_argument("--slot-load-state", nargs=2, action="append", default=[])
    parser.add_argument("--tdr-format", choices=tuple(TDR_FORMATS))
    args = parser.parse_args()
    binding = (args.slot_reference_deck, args.slot_dfise_grid, args.slot_parameter_sha256)
    if (any(binding) or args.slot_poly_parameters or args.slot_load_state) and not all(binding):
        parser.error("A SLOT binding requires a reference deck, a DF-ISE grid and a PAR hash")
    if args.case in {"bvds", "idvg"} and not all(binding):
        parser.error("This SLOT case requires explicit IALMob reference inputs")
    cmd = args.cmd.resolve(strict=True)
    launcher = args.launcher.resolve(strict=True)
    output = args.output.resolve()
    if output.is_relative_to(cmd.parent):
        parser.error("The output directory must be outside the input package")
    output.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=args.case + "-", dir=output))
    print(f"SLOT LDMOS {args.case} artifacts: {work}", flush=True)
    shutil.copytree(cmd.parent, work, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns(cmd.stem + "_vela", cmd.with_suffix(".vela.json").name))

    def staged_path(source):
        source = Path(source).resolve(strict=True)
        return work / source.relative_to(cmd.parent) if source.is_relative_to(cmd.parent) else source
    env = dict(os.environ, VELA_PYTHON=sys.executable, VELA_BIN=str(launcher.parent))
    command = [str(launcher), "--exit-on-failure", "--keep-intermediate", "--threads", "1"]
    if args.tdr_format:
        command.extend(("--tdr-format", args.tdr_format))
    if args.default_par:
        command.extend(["--default-par", str(staged_path(args.default_par))])
    if args.slot_reference_deck:
        command.extend(("--slot-reference-deck", str(staged_path(args.slot_reference_deck)),
                        "--slot-dfise-grid", str(staged_path(args.slot_dfise_grid)),
                        "--slot-parameter-sha256", args.slot_parameter_sha256))
        if args.slot_poly_parameters:
            path, digest = args.slot_poly_parameters
            command.extend(("--slot-poly-parameters", str(staged_path(path)), digest))
        for prefix, path in args.slot_load_state:
            command.extend(("--slot-load-state", prefix, str(staged_path(path))))
    with (work / "ctest-sd-sim.log").open("w", encoding="utf-8") as log:
        result = subprocess.run(
            [*command, cmd.name],
            cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        print((work / "ctest-sd-sim.log").read_text(encoding="utf-8", errors="replace")[-6000:],
              file=sys.stderr)
        return 1
    manifest, plan = qualify(args.case, work / cmd.name)
    if args.tdr_format:
        export = require_final_tdr(manifest, expected_format=args.tdr_format)
        if args.case == "idsat":
            qualify_idsat_tdr(work / plan["outputs"]["final_vtu"], export, launcher.parent)
        print(f"SLOT LDMOS {args.case} final TDR: {export['path']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
