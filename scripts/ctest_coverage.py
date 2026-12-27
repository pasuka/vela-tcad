"""Check CTest JUnit coverage without dropping duplicate test names."""
import argparse
from collections import Counter
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def summarize(names, suite):
    """Compare every registered occurrence, even across different test binaries."""
    expected = Counter(names)
    records = []
    for test in suite.iter("testcase"):
        status = test.get("status", "run")
        failed = test.find("failure") is not None or test.find("error") is not None
        skipped = test.find("skipped") is not None or status in ("notrun", "disabled")
        records.append(dict(name=test.attrib["name"], time=test.get("time"), status=status,
                            failed=failed or (status != "run" and not skipped), skipped=skipped))
    actual = Counter(item["name"] for item in records)
    return dict(registered=sum(expected.values()), count=len(records), tests=records,
                missing=dict(expected - actual), unexpected=dict(actual - expected),
                failures=[item["name"] for item in records if item["failed"]],
                skips=[item["name"] for item in records if item["skipped"]])


def complete(report):
    return report["count"] > 0 and not any(
        report[key] for key in ("missing", "unexpected", "failures", "skips")
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inventory", type=Path, help="ctest --show-only=json-v1 output")
    parser.add_argument("junit", type=Path, help="ctest --output-junit output")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    tests = json.loads(args.inventory.read_text(encoding="utf-8"))["tests"]
    report = summarize((test["name"] for test in tests), ET.parse(args.junit))
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in report.items() if key != "tests"}))
    return 0 if complete(report) else 1


if __name__ == "__main__":
    raise SystemExit(main())
