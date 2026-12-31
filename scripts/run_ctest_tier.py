"""Run one cumulative CTest selection and require complete JUnit coverage."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import time
import xml.etree.ElementTree as ET

from scripts.ctest_coverage import complete, summarize


TIERS = ("smoke", "standard", "full")
# Guard against an incomplete CMake configuration even if CTest returns success.
REQUIRED = {
    "smoke": {
        "ctest_coverage", "pn2d_ci_stage", "pn2d_ci_0v", "bvmethods_ci_stage",
        "bvmethods_ci_ABA_poisson", "sdevice_e2e_gates",
        *(f"sdevice_solver_switch_gate_contacts_{solver}"
          for solver in ("umfpack", "sparselu", "pardiso_mkl")),
    },
    "standard": {
        "trenchgate_igbt_iv_sdevice", "simplemos_idvg_sdevice", "bvmethods_ci_full_bv",
        "reference_sde_cases", "sde_sdevice_checks", "sentaurus_bv_modeling",
        "sentaurus_mos_modeling", "reference_u2022_singledevice_idvg_linear",
        "reference_u2022_bjtcurrentbc", "pn2d_ci_bv", "pn2d_ci_iv",
        "pn2d_ci_obtuse_delaunay", "pn2d_ci_obtuse_non_delaunay",
        *(f"pn2d_ci_{variant}-{direction}" for variant in
          ("P0", "P1", "P2", "P3", "D1", "D2", "G1", "G2")
          for direction in ("forward", "reverse")),
        *(f"reference_u2022_transportmodels_{model}{sweep}"
          for model in ("", "dg_") for sweep in ("idvg", "idvd")),
        "isothermal_pn_compensated_mesh_sweep",
        *(f"isothermal_{device}_sdevice" for device in ("pn", "bjt", "mos")),
    },
    "full": {
        "templates_ldmos_d5_idvd_sdevice", "trenchgate_igbt_bv_sdevice",
        "sdevice_rename_igbt_bv",
        *(f"sti_ldmos_bv_{case}" for case in ("input", "short", "full", "reference")),
        *(f"slot_ldmos_{case}_sdevice" for case in ("bvds", "idvg", "idvd", "idsat")),
        *(f"trenchgate_nmos_2d_{case}_sdevice" for case in ("idvg", "idvd", "diode_iv", "bvds")),
    },
}


def partition(tests, tiers):
    groups = {tier: [] for tier in TIERS}
    for test in tests:
        name = test["name"]
        props = {p["name"]: p["value"] for p in test["properties"]}
        labels = set(props.get("LABELS", [])).intersection(TIERS)
        if len(labels) != 1:
            raise ValueError(f"{name}: expected one tier, got {sorted(labels)}. Build all test targets first.")
        tier = labels.pop()
        if tier in tiers and (props.get("DISABLED") or not test.get("command")):
            raise ValueError(f"Unavailable {tier} test: {name}")
        groups[tier].append(name)
    for tier, names in groups.items():
        missing = REQUIRED[tier] - set(names)
        if tier in tiers and missing:
            raise ValueError(f"Missing {tier} registrations: {sorted(missing)}")
        for other in set(TIERS) - {tier}:
            misplaced = REQUIRED[other].intersection(names)
            if misplaced:
                raise ValueError(f"Expected {other}, found {tier}: {sorted(misplaced)}")
    selected = {name for tier in tiers for name in groups[tier]}
    for test in tests:
        if test["name"] in selected:
            for prop in test["properties"]:
                if prop["name"] == "DEPENDS" and set(prop["value"]) - selected:
                    raise ValueError(f"Unselected dependency of {test['name']}: {prop['value']}")
    return groups


def test_environment(build):
    env = os.environ.copy()
    if os.name == "nt":
        # Long Windows profile paths can exceed HDF5's filename limit. Use the
        # same canonical spelling for Python paths and resolved resource keys.
        tmp = build / "Testing" / "tmp"
        tmp.mkdir(parents=True, exist_ok=True)
        env.update(dict.fromkeys(("TEMP", "TMP", "TMPDIR"), str(tmp.resolve())))
    return env


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tier", choices=TIERS)
    parser.add_argument("--build-dir", type=Path, default=Path("build"))
    parser.add_argument("--parallel", type=int, default=4)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    if args.parallel < 1:
        parser.error("--parallel must be positive")
    build = args.build_dir.resolve()
    base = ["ctest", "--test-dir", str(build)]
    tiers = TIERS[:TIERS.index(args.tier) + 1]
    label = ["-L", "^(" + "|".join(tiers) + ")$"]

    def inventory(extra):
        raw = subprocess.check_output([*base, "--show-only=json-v1", *extra])
        return json.loads(raw)["tests"]

    groups = partition(inventory([]), tiers)
    names = [name for tier in tiers for name in groups[tier]]
    # CTest can automatically add fixture setup and cleanup tests across labels.
    actual = Counter(t["name"] for t in inventory(label))
    if actual != Counter(names):
        raise ValueError(f"Unexpected CTest selection: extra={actual - Counter(names)}, "
                         f"missing={Counter(names) - actual}")
    print("Registered", {k: len(v) for k, v in groups.items()}, "selected", len(names), flush=True)
    (build / "ctest-tiers.json").write_text(
        json.dumps(dict(selected=tiers, groups=groups), indent=2) + "\n", encoding="utf-8")
    if args.check_only:
        return 0
    junit = build / "ctest.xml"
    start = time.monotonic()
    result = subprocess.run([*base, *label, "--parallel", str(args.parallel), "--no-tests=error",
                             "--output-on-failure", "--output-junit", str(junit)],
                            env=test_environment(build))
    if result.returncode and not junit.exists():
        return result.returncode
    report = summarize(names, ET.parse(junit))
    report["wall_seconds"] = round(time.monotonic() - start, 2)
    (build / "ctest-coverage.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "tests"}))
    return result.returncode or int(not complete(report))


if __name__ == "__main__":
    raise SystemExit(main())
