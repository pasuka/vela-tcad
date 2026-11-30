"""Capture tracked CMD parsing and optional SDS stage configuration snapshots."""

from argparse import ArgumentParser
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def snapshot_sds(root):
    from vela_workbench_cases import prepare_cases

    env = {**os.environ, "PYTHONPATH": str(root / "scripts")}
    with TemporaryDirectory(prefix="sdevice-snapshot-") as temporary:
        catalog = Path(temporary) / "cases"
        prepare_cases(catalog)
        snapshots = {}
        for key, entry in read_json(catalog / "cases.json").items():
            directory = catalog / key
            env["VELA_LINEAR_SOLVER"] = entry["linear_solver"]
            result = subprocess.run(
                [sys.executable, "-B", "-m", "vela_sdevice", "sd-sim", "--check",
                 *entry["arguments"]],
                cwd=directory, env=env, capture_output=True, text=True,
                encoding="utf-8", errors="replace", timeout=120,
            )
            if result.returncode:
                raise RuntimeError(f"{key}: sd-sim --check failed\n{result.stdout}{result.stderr}")
            work = directory / entry["work"]
            plan = read_json(work / "stage_plan.json")
            snapshots[key] = {
                "stage_plan": plan,
                "decks": [read_json(work / stage["deck"]) for stage in plan["stages"]],
            }
        return snapshots


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--checkout", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check-sds", action="store_true",
                        help="also run the source sd-sim frontend in check-only mode for each SDS case")
    args = parser.parse_args()
    root = args.checkout.resolve()
    sys.path.insert(0, str(root / "scripts"))
    from vela_sdevice.cmd_parser import parse_cmd_file

    tracked = subprocess.check_output(
        ["git", "-c", "core.fsmonitor=false", "ls-files", "-z", "--", "*.cmd"], cwd=root,
    ).decode("utf-8").split("\0")
    report = {"cmds": {path: parse_cmd_file(root / path) for path in sorted(set(tracked) - {""})}}
    if args.check_sds:
        report["sds_checks"] = snapshot_sds(root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n",
                           encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
