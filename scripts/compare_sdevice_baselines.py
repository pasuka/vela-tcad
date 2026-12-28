"""Compare complete sets of sd-sim CTest recordings without assuming directory order."""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import re
from collections import defaultdict
import json
from pathlib import Path

from sdevice_baseline import digest, measurement_identity, read
from vela_sdevice.output_metadata import indexed_accepted_records


def resolve_bindings(directory, stage, deck, inputs):
    """Replace only validated path tokens, retaining every other byte of the deck."""
    raw = (directory / deck).read_bytes()
    ial = stage["solver"].get("mobility", {}).get("ialmob", {})
    for owner, key, role in (
        (stage["geometry"], "external_averagebox_couples_file", "transport_couples"),
        (ial, "geometry_file", "geometry_file"),
        (ial, "avalanche_geometry_file", "avalanche_geometry_file"),
    ):
        if not owner or key not in owner:
            continue
        item = inputs[role]
        token = json.dumps(owner[key]).encode()
        if (item["path"] != owner[key] or not re.fullmatch("[0-9a-f]{64}", item["sha256"])
                or raw.count(token) != 1):
            raise ValueError(f"Invalid binding for {key} in {directory / deck}")
        owner[key] = role + ":" + item["sha256"]
        raw = raw.replace(token, json.dumps(owner[key]).encode())
    stage["bound_deck_sha256"] = hashlib.sha256(raw).hexdigest()


def effective(run):
    data = deepcopy(run)
    for stage in data["stages"]:
        if "bound_deck_sha256" in stage:
            del stage["deck_sha256"]
    return data


def valid_measurement(result, request):
    """Check shape as well as identity, even for two equally damaged recordings."""
    if result["status"] != "ok":
        return result["status"] in ("frame_unavailable", "field_unavailable", "component_unavailable",
                                    "nonfinite_field", "outside_mesh", "ambiguous_interface")

    def numeric_list(values, size):
        return (isinstance(values, list) and len(values) == size
                and all(type(x) in (int, float) for x in values))

    if not isinstance(result.get("unit"), str) or not result["unit"]:
        return False
    if request.get("coordinates"):
        node = result.get("node_id")
        if type(node) is not int or node < 0 or not numeric_list(result.get("point_um"), 2):
            return False
    if request.get("component") == "vector":
        return numeric_list(result.get("value"), 3)
    return type(result.get("value")) in (int, float)


def verify_measurements(directory, run, plan):
    """Check the publication links and join each PLT sample to its accepted CSV row."""
    identity = measurement_identity(directory)
    manifest = read(directory / "run_manifest.json")
    index_path = directory / "output_index.json"
    index = read(index_path) if index_path.is_file() else {}
    expected = identity["requests"]
    declared = "current_plot" in manifest or "current_plot" in index
    if "current_plot" not in run:
        if expected or declared or identity["sha256"]:
            raise ValueError(f"Legacy baseline has no CurrentPlot coverage: {directory}")
        return
    if run["current_plot"] != identity:
        raise ValueError(f"Invalid CurrentPlot identity: {directory}")
    if plan.get("cmd", {}).get("execution_ir") and not (directory / "execution_ir.json").is_file():
        raise ValueError(f"Missing CurrentPlot request source: {directory}")
    if not expected and not declared and not identity["sha256"]:
        return
    if (not expected or not identity["sha256"] or manifest.get("output_index") != index_path.name
            or manifest.get("current_plot") != "current_plot.json"
            or index.get("current_plot") != "current_plot.json"
            or index.get("schema") != "vela.output_index.v1"):
        raise ValueError(f"Missing or inconsistent CurrentPlot publication: {directory}")

    report = read(directory / "current_plot.json")
    # json.loads accepts NaN, Infinity and overflowing exponents.
    json.dumps(report, allow_nan=False)
    if (report["schema"] != "vela.current_plot.v1" or report["requests"] != expected
            or len(report["stages"]) != len(plan["stages"])
            or len(index["stages"]) != len(plan["stages"])):
        raise ValueError(f"Invalid CurrentPlot requests or stages: {directory}")
    offsets = defaultdict(int)
    unavailable = 0
    for i, (entry, stage, output) in enumerate(zip(
            plan["stages"], report["stages"], index["stages"], strict=True)):
        curve = output["curve"]
        points = [p for p, _ in indexed_accepted_records(directory / entry["csv"])]
        name = entry["current_file"]
        if (not curve or stage["stage"] != i or output["stage"] != i
                or stage["current_file"] != name or curve["file"] != name
                or stage["first_row"] != offsets[name] or curve["first_row"] != offsets[name]
                or output["accepted_points"] != len(points) or run["stages"][i]["accepted_points"] != len(points)):
            raise ValueError(f"Invalid CurrentPlot stage {i}: {directory}")
        if entry.get("plt_write") == "all_accepted_steps" and len(stage["samples"]) != len(points):
            raise ValueError(f"Missing CurrentPlot samples in stage {i}: {directory}")
        last = -1
        for sample, accepted, time in zip(stage["samples"], curve["accepted_indices"], curve["t"], strict=True):
            if (type(accepted) is not int or not last < accepted < len(points) or type(time) not in (int, float)
                    or sample["accepted_index"] != accepted or sample["point_index"] != points[accepted]
                    or sample["t"] != time or len(sample["values"]) != len(expected)):
                raise ValueError(f"Invalid CurrentPlot row in stage {i}: {directory}")
            last = accepted
            for value, request in zip(sample["values"], expected, strict=True):
                if not valid_measurement(value, request["request"]):
                    raise ValueError(f"Invalid CurrentPlot value in stage {i}: {directory}")
                unavailable += value["status"] != "ok"
        offsets[name] += len(stage["samples"])
    if unavailable != report["unavailable"]:
        raise ValueError(f"Invalid CurrentPlot availability count: {directory}")


def collect(root, environments=None):
    cases = defaultdict(list)
    for path in sorted(root.glob("*/*/baseline.json")):
        run = read(path)
        directory = path.parent
        case = directory.parent.name
        plan = read(directory / "stage_plan.json")
        stages = run["stages"]
        if run["exit_code"] or not stages or len(stages) != len(plan["stages"]):
            raise ValueError(f"Incomplete solver run: {path}")
        if not run["inputs"].get("cmd") or not run["inputs"].get("grid"):
            raise ValueError(f"Missing input identities: {path}")
        if run.get("field_sha256") != digest(directory / "final.vtu"):
            raise ValueError(f"Invalid final field: {path}")
        binding = directory / "slot_ialmob_binding.json"
        inputs = read(binding)["inputs"] if binding.is_file() else None
        for index, (stage, entry) in enumerate(zip(stages, plan["stages"])):
            if (stage["index"] != index or stage["runner_exit_code"] or not stage["accepted_points"]
                    or not (stage["goal_reached"] or stage.get("stop_criterion_reached"))):
                raise ValueError(f"Incomplete stage {index}: {path}")
            for key in ("deck", "csv"):
                expected = stage["deck_sha256" if key == "deck" else "curve_sha256"]
                if digest(directory / entry[key]) != expected:
                    raise ValueError(f"Invalid {key} at stage {index}: {path}")
            if inputs:
                resolve_bindings(directory, stage, entry["deck"], inputs)
        try:
            verify_measurements(directory, run, plan)
        except (KeyError, TypeError, AttributeError, ValueError) as error:
            raise ValueError(f"CurrentPlot validation failed in {directory}: {error}") from error
        if environments is not None:
            # Keep provenance separate from equality of the recorded artifacts.
            settings = directory / "numerical_environment.json"
            environments[case].append({
                "inputs": run["inputs"], "profile": run["profile"],
                "linear_solver_override": run["linear_solver_override"],
                "settings": read(settings) if settings.is_file() else None,
            })
        cases[case].append(run)
    for runs in cases.values():
        runs.sort(key=lambda run: json.dumps(effective(run), sort_keys=True))
    return cases


def summary(run):
    return {
        "current_plot": run.get("current_plot", {"coverage": "legacy_unverified"}),
        "inputs": run["inputs"], "profile": run["profile"], "constants": run["constants"],
        "linear_solver_override": run["linear_solver_override"], "field_sha256": run["field_sha256"],
        "stages": [
            {**{k: stage[k] for k in ("index", "kind", "accepted_points", "deck_sha256", "curve_sha256",
                                      "reported_arithmetic_precision", "reached_voltages_V")},
             "geometry": stage["geometry"],
             "bound_deck_sha256": stage.get("bound_deck_sha256"),
             "solver": {k: stage["solver"][k] for k in (
                 "method", "state_variables", "primary_variable_coordinates", "coupled_operator",
                 "compensated_population_state", "recombination", "carrier_statistics",
                 "bandgap_narrowing", "mobility", "impact_ionization", "electron_quantum_potential"
             ) if k in stage["solver"]}}
            for stage in run["stages"]
        ],
    }


def compare(reference, candidate, inventory):
    expected = {test["name"] for test in inventory["tests"] if "--launcher" in test.get("command", [])}
    if not expected:
        raise ValueError("No sd-sim cases in the selected CTest inventory")
    left_env, right_env = defaultdict(list), defaultdict(list)
    left, right = collect(reference, left_env), collect(candidate, right_env)
    report = {}
    for case in sorted(expected | set(left) | set(right)):
        a, b = left.get(case, []), right.get(case, [])
        if case not in expected:
            status = "unexpected"
        elif not a or not b:
            status = "missing"
        elif a != b:
            status = ("relocated_inputs" if list(map(effective, a)) == list(map(effective, b))
                      else "changed")
        else:
            status = "identical"
        result = {"status": status, "reference": list(map(summary, a))}
        if status != "identical":
            result["candidate"] = list(map(summary, b))
        before, after = left_env[case], right_env[case]
        if any(item["settings"] is not None for item in before + after):
            for items in (before, after):
                items.sort(key=lambda x: json.dumps(x, sort_keys=True))
            complete = bool(before and after) and all(item["settings"] is not None for item in before + after)
            result["environment"] = {
                "status": ("same" if before == after else "different") if complete else "incomplete",
                "reference": before, "candidate": after,
            }
        report[case] = result
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "candidate", "inventory", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    report = compare(args.reference, args.candidate, read(args.inventory))
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    failures = {name: row["status"] for name, row in report.items() if row["status"] not in ("identical", "relocated_inputs")}
    relocated = sum(row["status"] == "relocated_inputs" for row in report.values())
    print(f"Matching numerical cases: {len(report) - len(failures)}/{len(report)} (relocated inputs: {relocated})")
    for case, item in report.items():
        if "environment" in item and item["environment"]["status"] != "same":
            print(f"Check numerical environment for {case}: {item['environment']['status']}")
    if failures:
        print(json.dumps(failures, indent=2))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
