"""Check stage arrays, diagnostic CSVs and optional retained solver traces.

Run after compare_sdevice_baselines.py on the same two recording directories.
Requires h5py only for this additional check.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re

from sdevice_baseline import digest, read


EVENTS = ("solve_trace:", "step_control:", "external_circuit:",
          "Four-field DG Newton update ", "Density-gradient outer iter ", "Newton iter ")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def stage_arrays(folder, recording):
    import h5py

    plan = read(folder / "stage_plan.json")["stages"]
    if not plan or len(plan) != len(recording["stages"]):
        raise ValueError(f"Incomplete stage plan in {folder}")
    arrays = {}
    seen = set()
    for stage in plan:
        # The recorder copies each state to the top level under its basename.
        name = Path(stage.get("output_state") or "").name
        path = folder / name
        if not name or name in seen or not path.is_file() or path.is_symlink():
            raise ValueError(f"Missing or ambiguous state at {path}")
        seen.add(name)
        with h5py.File(path, "r") as archive:
            count = len(arrays)

            def collect(key, item):
                if isinstance(item, h5py.Dataset):
                    if item.dtype.kind not in "fiu" or item.shape is None:
                        raise ValueError(f"Unsupported dataset at {path}:{key}")
                    arrays[name, key] = (item.dtype.str, str(item.shape), sha(item[...].tobytes()))

            archive.visititems(collect)
            if len(arrays) == count:
                raise ValueError(f"No numerical data in {path}")
    return arrays


def trace_digest(path):
    messages = []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            payload = re.sub(r"^\[[^]]+\] \[[^]]+\] ", "", line.rstrip("\r\n"))
            if payload.startswith(EVENTS):
                messages.append(payload)
    counts = tuple(sum(m.startswith(prefix) for m in messages) for prefix in EVENTS)
    return counts + (sha("\n".join(messages).encode()),)


def snapshot(root, trace_root=None):
    runs, manifests = {}, {}
    for path in sorted(root.glob("*/*/baseline.json")):
        data = read(path)
        folder, case = path.parent, path.parent.parent.name
        identity = {k: data[k] for k in ("inputs", "profile", "linear_solver_override")}
        key = (case, sha(json.dumps(identity, sort_keys=True).encode()))
        if data["exit_code"] or key in runs:
            raise ValueError(f"Failed or ambiguous recording at {folder}")
        runs[key] = {
            "state": stage_arrays(folder, data),
            "csv": {(p.name,): (digest(p),) for p in folder.glob("*.csv")},
            "trace": {},
        }
        if trace_root is not None:
            manifest = digest(folder / "run_manifest.json")
            if manifest in manifests:
                raise ValueError(f"Ambiguous trace manifest at {folder}")
            manifests[manifest] = key

    if not runs:
        raise ValueError(f"No recordings at {root}")
    if trace_root is not None:
        for log in sorted(trace_root.rglob("stage*_runner.log")):
            manifest = log.parent / "run_manifest.json"
            key = manifests.get(digest(manifest)) if manifest.is_file() else None
            if key is None or (log.name,) in runs[key]["trace"]:
                raise ValueError(f"Unbound or duplicate trace at {log}")
            runs[key]["trace"][(log.name,)] = trace_digest(log)
        if not any(any(row[:-1]) for r in runs.values() for row in r["trace"].values()):
            raise ValueError(f"No numerical traces at {trace_root}")
    return runs


def compare(base, candidate, output):
    if not base or base.keys() != candidate.keys():
        raise ValueError("Empty or mismatched command sets")
    headers = {
        "state": (["file", "dataset"], ["dtype", "shape"]),
        "csv": (["file"], []),
        "trace": (["file"], [prefix.strip().rstrip(":") for prefix in EVENTS]),
    }
    totals = Counter(cases=len({key[0] for key in base}), commands=len(base),
                     traced_commands=sum(bool(r["trace"]) for r in base.values()),
                     archives=sum(len({file for file, _ in r["state"]}) for r in base.values()))
    output.mkdir(parents=True, exist_ok=False)
    for kind, (keys, columns) in headers.items():
        with (output / f"{kind}-comparison.csv").open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["CTest", "input_identity", *keys,
                             *["reference_" + col for col in columns + ["sha256"]],
                             *["candidate_" + col for col in columns + ["sha256"]], "match"])
            missing = ("",) * (len(columns) + 1)
            for key in sorted(base):
                left, right = base[key][kind], candidate[key][kind]
                for entry in sorted(left.keys() | right.keys()):
                    a, b = left.get(entry, missing), right.get(entry, missing)
                    writer.writerow([*key, *entry, *a, *b, a == b])
                    totals[kind] += 1
                    if a != b:
                        totals[kind + "_different"] += 1
                    if kind == "trace" and entry in left:
                        totals.update(dict(zip(columns, a[:-1])))
    (output / "summary.json").write_text(json.dumps(totals, indent=2) + "\n", encoding="utf-8")
    if any(name.endswith("_different") for name in totals):
        raise ValueError(f"Numerical artifacts differ, see {output}")
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--trace-roots", nargs=2, type=Path, default=(None, None),
                        metavar=("REFERENCE_BUILD", "CANDIDATE_BUILD"))
    args = parser.parse_args()
    reference = snapshot(args.reference, args.trace_roots[0])
    candidate = snapshot(args.candidate, args.trace_roots[1])
    print(json.dumps(compare(reference, candidate, args.output), indent=2))


if __name__ == "__main__":
    main()
