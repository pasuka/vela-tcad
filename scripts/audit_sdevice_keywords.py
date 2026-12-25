"""Inventory Math occurrences in CMD fixtures and retain the scope of CTest evidence."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

if __package__:
    from .vela_sdevice.cmd_parser import parse_cmd_file
    from .vela_sdevice.keyword_audit import math_keywords
else:
    from vela_sdevice.cmd_parser import parse_cmd_file
    from vela_sdevice.keyword_audit import math_keywords

ROOT = Path(__file__).resolve().parents[1]


def audit_deck(path):
    sources = []
    ir = parse_cmd_file(path, math_sources=sources)
    rows = math_keywords(sources, ir, {})
    warnings = [{k: w[k] for k in ("id", "line", "text")} for w in ir["warnings"]]
    for row in rows:
        if row.get("finding") == "W102" and not any(
                w["id"] == "W102" and w["line"] == row["line"]
                and w["text"].split("=")[0].strip().lower() == row["keyword"].lower()
                for w in warnings):
            raise ValueError(f"{path}:{row['line']}: missing W102 for {row['keyword']}")
        row["evidence"] = "warnings" if row.get("finding") == "W102" else (
            "verdict" if row["status"] == "blocked" else "math_source")
    return {"verdict": ir["verdict"], "math_source": sources,
            "controls": rows, "warnings": warnings, "errors": ir["errors"]}


def fixtures():
    root = ROOT / "tests/fixtures/sdevice"
    return {path.relative_to(root).as_posix(): audit_deck(path) for path in sorted(root.rglob("*.cmd"))}


def registered_tests(inventory):
    """Use names and launcher arguments, never file locations or machine paths."""
    entries = {}
    for test in inventory["tests"]:
        name, args = test["name"], test.get("command", [])
        if name in ("sdevice_keyword_matrix", "sdevice_cmd_parser"):
            role = "parse"
        elif name == "sdevice_keyword_behavior":
            role = "paired_solve"
        elif "--launcher" in args:
            role = "check" if "--check" in args else "launcher"
        elif name.startswith("sdevice_"):
            role = "suite"
        else:
            continue
        entries[name] = {"entry": next((Path(a).name for a in args if a.endswith(".py")), name),
                         "role": role, "evidence": "registered_only"}
    if not entries:
        raise ValueError("No sd-sim tests registered")
    return entries


def validate_pairs(rows):
    """Reject partial reports, unrelated decks and stale or absent runner traces."""
    required = {"", "Method=Blocked", "Method=ParDiSo", "SubMethod=Pardiso", "Transient=BE",
                "NumberOfSolverThreads=3", "NumberOfThreads=2", "WallClock", "PlotExplicit"}
    policies = {"sparselu": required}
    if any(r["backend"] == "pardiso_mkl" for r in rows):
        policies["pardiso_mkl"] = {"NumberOfSolverThreads=1", "NumberOfSolverThreads=2"}
    expected = {(backend, control) for backend, keys in policies.items() for control in keys}
    if len(rows) != len(expected) or {(r["backend"], r["control"]) for r in rows} != expected:
        raise ValueError("Incomplete or duplicate keyword pairs")
    reference = next(r for r in rows if not r["control"])
    for row in rows:
        control = row["control"]
        cmd = row["expanded_cmd"]
        if (not row["stages"] or row["exit_code"] or row["check_only"]
                or not all(s["goal_reached"] for s in row["stages"])):
            raise ValueError(f"Incomplete keyword solve for {control}")
        expected_cmd = reference["expanded_cmd"].replace("Math {\n  ", "Math {\n  " + control, 1)
        if cmd != expected_cmd or "Math {\n  " + control not in cmd:
            raise ValueError(f"Unexpected CMD difference for {control}")
        if [r["text"] for r in row["math_keywords"]] != ([control] if control else []):
            raise ValueError(f"Mismatched Math controls for {control}")
        for entry in row["math_keywords"]:
            if entry["status"] in {"ignored", "not_applicable", "unsupported"} and (
                    entry.get("finding") != "W102" or not any(
                    w["id"] == "W102" and w["line"] == entry["line"] and w["text"] == control
                    for w in row["input_warnings"])):
                raise ValueError(f"Missing warning for {control}")
        counts = {key for stage in row["stages"]
                  for key, count in stage["linear_solve_trace"].get("completed", {}).items() if count > 0}
        if counts != {row["backend"]}:
            raise ValueError(f"Unverified backend for {control}")


def matrix(inventory=None, proof=None):
    data = {"schema": "vela.sdevice_keyword_matrix.v1", "fixtures": fixtures()}
    if inventory is not None:
        data["ctest"] = registered_tests(inventory)
    if proof is not None:
        cases = data.get("ctest", {})
        if "sdevice_keyword_behavior" not in cases or proof.get("schema") != "vela.keyword_pairs.v1":
            raise ValueError("Expected registered paired solves and matching evidence")
        rows = proof["cases"]
        validate_pairs(rows)
        cases["sdevice_keyword_behavior"].update(evidence="paired_runs", runs=rows)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, help="ctest --show-only=json-v1 output")
    parser.add_argument("--proof", type=Path, help="evidence from sdevice_keyword_behavior")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    report = matrix(*(json.loads(p.read_bytes()) if p else None for p in (args.inventory, args.proof)))
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
