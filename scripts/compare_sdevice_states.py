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


def command_key(case, data):
    identity = {k: data[k] for k in ("inputs", "profile", "linear_solver_override")}
    return case, sha(json.dumps(identity, sort_keys=True).encode())


def profile_migrations(reference, candidate, requests):
    """Validate explicit named-to-unnamed changes before matching any state archives."""
    from compare_sdevice_baselines import collect, effective

    if not isinstance(requests, list) or not requests:
        raise ValueError("Expected a nonempty list of profile migrations")
    pending = set()
    for row in requests:
        if (not isinstance(row, dict) or set(row) != {"case", "cmd_sha256", "profile"}
                or not all(isinstance(v, str) and v for v in row.values())
                or not re.fullmatch("[0-9a-f]{64}", row["cmd_sha256"])):
            raise ValueError("Expected case, cmd_sha256 and original profile for each migration")
        key = row["case"], row["cmd_sha256"], row["profile"]
        if key in pending:
            raise ValueError(f"Duplicate migration: {key}")
        pending.add(key)

    def index(root):
        result = {}
        for case, runs in collect(root).items():
            for run in runs:
                key = command_key(case, run)
                if key in result:
                    raise ValueError(f"Ambiguous command in {case}")
                result[key] = effective(run)
        return result

    left, right = index(reference), index(candidate)
    mapping = {}
    used = set()
    for old, run in left.items():
        case = old[0]
        selector = case, run["inputs"]["cmd"], run["profile"]
        if selector in pending:
            if selector in used:
                raise ValueError(f"Ambiguous migration in {case}")
            used.add(selector)
            run["profile"] = None
        new = command_key(case, run)
        if right.pop(new, None) != run:
            raise ValueError(f"Migration does not explain recorded differences in {case}")
        mapping[old] = new
    if pending != used or right:
        raise ValueError("Unused profile migrations or unexpected candidate recordings")
    return mapping


def snapshot(root, trace_root=None):
    runs, manifests = {}, {}
    for path in sorted(root.glob("*/*/baseline.json")):
        data = read(path)
        folder, case = path.parent, path.parent.parent.name
        key = command_key(case, data)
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


def compare_recordings(reference, candidate, output, *, trace_roots=(None, None), migrations=None):
    mapping = None if migrations is None else profile_migrations(reference, candidate, migrations)
    left = snapshot(reference, trace_roots[0])
    right = snapshot(candidate, trace_roots[1])
    if mapping is not None:
        if mapping.keys() != left.keys() or set(mapping.values()) != right.keys():
            raise ValueError("Profile migration does not cover the snapshots")
        right = {old: right[new] for old, new in mapping.items()}
    results = compare(left, right, output)
    if mapping is not None:
        changes = [{"case": old[0], "reference_id": old[1], "candidate_id": new[1]}
                   for old, new in sorted(mapping.items()) if old != new]
        report = {"requests": migrations, "matched": changes}
        (output / "profile-migrations.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--trace-roots", nargs=2, type=Path, default=(None, None),
                        metavar=("REFERENCE_BUILD", "CANDIDATE_BUILD"))
    parser.add_argument("--profile-migrations", type=Path, metavar="JSON",
                        help="Verify listed migrations from named profiles to explicit controls")
    args = parser.parse_args()
    requests = None
    if args.profile_migrations is not None:
        requests = read(args.profile_migrations)
        if not isinstance(requests, list):
            parser.error("Expected a list of profile migrations")
    results = compare_recordings(args.reference, args.candidate, args.output,
                                 trace_roots=args.trace_roots, migrations=requests)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
