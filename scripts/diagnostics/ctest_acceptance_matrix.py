"""Inventory CTest entries and join explicit device-stage evidence without inferring a pass."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


# These descriptions identify the independent comparison, not a Newton stop.
# Preserve the runner as provenance when the test is disabled at configure time.
PROFILES = {
    "simplemos_idvg_sdevice": ("SimpleMOS", "51 points, max full-scale and endpoint <=2%", "unverified", "unverified", "run_mos_sdevice_ci.py"),
    "templates_ldmos_d5_idvd_sdevice": ("LDMOS", "median/p95/Ron/end/ratio <=5/12/10/10/8%", "enforce <=0.1%", "unverified", "analyze_templates_ldmos_stage4_d5.py"),
    "trenchgate_igbt_iv_sdevice": ("IGBT-IV", "sample grid and endpoint relative <=0.5%", "unverified", "unverified", "run_trenchgate_igbt_ci.py"),
    "trenchgate_igbt_bv_sdevice": ("IGBT-BV", "first 1e-9 A/um, inner 546.277145 +/-2 V, positive drop", "unverified", "unverified", "run_trenchgate_igbt_ci.py"),
    "sdevice_e2e_gates": ("CMD validation", "n/a", "n/a", "n/a", "sdevice_acceptance.py"),
    "reference_u2022_bjtcurrentbc": ("BJT", "runner-specific", "unverified", "unverified", "run_reference_u2022_ci.py"),
    "reference_u2022_transportmodels_idvg": ("TransportModels", "linear and saturation curves, DIBL", "checkpoints <=1e-14 A/um or <=1%", "unverified", "run_reference_u2022_ci.py"),
    "pn2d_ci_0v": ("PN2D-0V", "contract", "see contract", "enforce 0 V", "run_pn2d_ci.py"),
    "pn2d_ci_iv": ("PN2D-IV", "coverage and curve", "see contract", "enforce 0 and 0.2 V", "run_pn2d_ci.py"),
    "pn2d_ci_bv": ("PN2D", "coverage, curve and knee", "see contract", "enforce 0 V and required biases", "run_pn2d_ci.py"),
    "bvmethods_ci_full_bv": ("BVMethods", "runner-specific", "unverified", "unverified", "run_bvmethods_ci.py"),
    **{f"sti_ldmos_bv_{step}": ("STI-" + step, "runner-specific", "unverified", "unverified", "sti_ldmos_bv.py")
       for step in ("input", "short", "full", "reference")},
    **{f"slot_ldmos_{step}_sdevice": ("SLOT-" + step, "runner-specific", "unverified", "unverified", "CMakeLists.txt")
       for step in ("bvds", "idvg", "idvd", "idsat")},
}


def mode(cfg):
    if isinstance(cfg, bool):
        return "report" if cfg else "off"
    if not cfg.get("enabled", True):
        return "off"
    return cfg.get("mode", "off")


def stage_record(deck, rows):
    solver = deck["solver"]
    method = solver.get("method", "unspecified")
    bv = solver.get("coupled_operator") == "bvmethods_tri3_qf"
    density = solver.get("state_variables", "potential_density" if bv else "") == "potential_density"
    rule = solver.get("population_stopping_rule", "native_approx" if density and bv else "legacy")
    native = rule == "native_approx"
    compensated = solver.get("compensated_population_state", False)
    dc = deck.get("sweep", {}).get("external_circuit", {})
    coupled = dc.get("solver") == "coupled_newton"
    outer = dc.get("physical_acceptance_mode", "auto") if coupled else solver.get(
        "population_physical_acceptance_mode", "auto")
    enforce = outer == "enforce" or (outer == "auto" and not native)
    def effective(m):
        if method != "newton":
            return "n/a"
        if compensated:
            return m
        return "report" if m == "enforce" and not enforce else m

    carrier = mode(solver.get("carrier_row_convergence", {}))
    closure = mode(solver.get("global_continuity_closure", {}))
    load = dc.get("load_line_convergence_mode", "enforce") if dc else "n/a"
    reasons = Counter()
    failures = Counter()
    for row in rows:
        if row.get("converged", "").lower() in ("0", "false"):
            failures[row.get("failure_reason") or "unspecified"] += 1
        elif row.get("converged", "").lower() in ("1", "true"):
            reasons[row.get("newton_convergence_reason") or "unrecorded"] += 1
        else:
            reasons["outcome_unknown"] += 1
    rhs = solver.get("population_rhs_convergence", {})
    return dict(method=method, coordinates=solver.get("primary_variable_coordinates", "unit" if bv else "physical"),
                block_gate=mode(solver.get("block_absolute_convergence", {})),
                carrier_thresholds=json.dumps(solver.get("carrier_row_convergence", {}), sort_keys=True),
                closure_thresholds=json.dumps(solver.get("global_continuity_closure", {}), sort_keys=True),
                stop_policy=("compensated" if compensated else rule) if method == "newton" else "n/a",
                update=json.dumps(dc.get("coupled_update_convergence", solver.get(
                    "population_update_convergence", {})), sort_keys=True),
                rhs=json.dumps(rhs, sort_keys=True), physical_configured=outer,
                carrier_configured=carrier, carrier_effective=effective(carrier),
                closure_configured=closure, closure_effective=effective(closure),
                load_configured=load, load_effective=effective(load) if coupled and native else load,
                load_limit_V=dc.get("residual_tolerance_V", 1e-6) if dc else "",
                kcl_coupled=effective("enforce") if coupled else "n/a",
                correction_requested=rhs.get("check_rhs_after_update", False),
                correction_kept=sum(n for k, n in reasons.items() if k.endswith("_correction_kept")),
                correction_reverted=sum(n for k, n in reasons.items() if k.endswith("_correction_reverted")),
                stop_counts=json.dumps(reasons, sort_keys=True), failed_counts=json.dumps(failures, sort_keys=True))


def cases(tests, junit):
    statuses = {}
    if junit:
        for tc in ET.parse(junit).iter("testcase"):
            statuses[tc.attrib["name"]] = ("failed" if tc.find("failure") is not None or tc.find("error") is not None
                                           else "skipped" if tc.find("skipped") is not None
                                           else "passed" if tc.get("status") == "run" else tc.get("status", "unrecorded"))
    seen = set()
    for test in tests:
        name = test["name"]
        seen.add(name)
        props = {p["name"]: p["value"] for p in test.get("properties", [])}
        yield name, ("disabled" if props.get("DISABLED") else statuses.get(name, "not-observed")), props.get("LABELS", [])
    for name in sorted(PROFILES.keys() - seen):
        yield name, "not-registered", []


def write_table(path, data):
    if not data:
        raise ValueError(f"missing records for {path}")
    with path.open("w", encoding="utf-8", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--junit", type=Path)
    p.add_argument("--evidence", type=Path, help="JSON list of case, deck, csv and origin; paths relative to manifest")
    args = p.parse_args()
    tests = json.loads(subprocess.check_output(
        ["ctest", "--test-dir", str(args.build), "--show-only=json-v1"], text=True))["tests"]
    if not tests or any(t["name"].endswith("_NOT_BUILT") for t in tests):
        raise ValueError("CTest inventory empty or incomplete, build all targets first")
    args.output.mkdir(parents=True, exist_ok=True)
    inventory = []
    executables = {t["name"]: Path(t.get("command", ["unknown"])[0]).name for t in tests}
    for name, status, labels in cases(tests, args.junit):
        case, iv, kcl, fields, source = PROFILES.get(name, ("", "unclassified", "unclassified", "unclassified", ""))
        executable = executables.get(name, "")
        scope = ("device" if case and case != "CMD validation" else "check-only" if case
                 else "test-binary" if executable.startswith("test_") else "unclassified")
        inventory.append(dict(test=name, status=status, scope=scope, executable=executable,
                              labels="|".join(labels), case=case,
                              iv_gate=iv, kcl_gate=kcl, local_fields=fields, provenance=source))
    write_table(args.output / "tests.csv", inventory)
    if args.evidence:
        stages = []
        for record in json.loads(args.evidence.read_text(encoding="utf-8")):
            deck = args.evidence.parent / record["deck"]
            table = args.evidence.parent / record["csv"]
            match = next((e for e in inventory if e["case"] == record["case"]), None)
            with table.open(encoding="utf-8-sig", newline="") as stream:
                data = stage_record(json.loads(deck.read_text(encoding="utf-8")), csv.DictReader(stream))
            stages.append(dict(case=record["case"], stage=record["deck"], origin=record["origin"],
                               related_test=match["test"] if match else "", **data))
        write_table(args.output / "stages.csv", stages)
    print(json.dumps(dict(registered=len(tests), status=Counter(t["status"] for t in inventory))))


if __name__ == "__main__":
    main()
