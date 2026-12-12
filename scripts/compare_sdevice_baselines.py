"""Compare complete sets of sd-sim CTest recordings without assuming directory order."""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import re
from collections import defaultdict
import json
from pathlib import Path

from sdevice_baseline import digest, read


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
