"""Replay audited solver inputs on the original and requested binary64 backends."""
import argparse
from decimal import Decimal
import json
import os
from pathlib import Path
import subprocess
import tempfile

from audit_sdevice_matrices import REPLAY_CONTROLS
from sdevice_baseline import digest, read


def check_sample(root, row):
    directory = root / row["directory"]
    if directory.resolve().parent != root.resolve() or "error" in row:
        raise ValueError("expected a successful local sample")
    info = read(directory / "sample.json")
    for key in ("rows", "nnz", "coordinates", "backend", "mantissa_bits",
                "precision_mode", "backend_mantissa_bits"):
        if info.get(key) != row.get(key):
            raise ValueError(f"changed sample metadata: {key}")
    if digest(directory / "matrix.mtx") != row["matrix"] or digest(directory / "vectors.csv") != row["vectors"]:
        raise ValueError("changed matrix or vectors")
    return directory


def replay_environment(row):
    env = os.environ.copy()
    settings = row.get("replay_environment")
    if settings is not None:
        if set(settings) != set(REPLAY_CONTROLS):
            raise ValueError("unexpected replay controls")
        for key in REPLAY_CONTROLS:
            value = settings[key]
            if value is None:
                env.pop(key, None)
            elif isinstance(value, str):
                env[key] = value
            else:
                raise ValueError(f"invalid numerical setting for {key}")
    return env


def replay(executable, directory, backend, row):
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "result.json"
        run = subprocess.run([str(executable), backend, str(output), "--sample", str(directory)],
                             text=True, capture_output=True, timeout=600, env=replay_environment(row))
        if run.returncode:
            raise RuntimeError(run.stderr[-700:] or f"exit {run.returncode}")
        report = read(output)
    result, = report["systems"]
    if (report["status"] != "pass" or report["backend"] != backend
            or result["source_backend"] != row["backend"]
            or result["coordinate_scope"] != "solver_input_only"
            or any(result[k] != row[k] for k in ("rows", "nnz", "mantissa_bits"))):
        raise ValueError("inconsistent replay result")
    difference = Decimal(result["direction_difference_inf"])
    scale = Decimal(result["reference_inf"])
    result["relative_direction_difference"] = str(difference / scale) if scale else None
    if backend == row["backend"]:
        if difference:
            result["error"] = "same-backend direction changed"
        if "backend_mantissa_bits" in row and row["backend_mantissa_bits"] != result["backend_mantissa_bits"]:
            result["error"] = "same-backend working precision changed"
    return result


def run(samples, executable, output, backends):
    records = read(samples / "summary.json")
    if not records or len({r["key"] for r in records}) != len(records):
        raise ValueError("empty or duplicate sample set")
    output.mkdir(parents=True, exist_ok=False)
    results = []
    for row in records:
        # A native extended direction must never be converted through binary64.
        targets = [row["backend"]]
        if row["mantissa_bits"] == 53:
            targets.extend(backends)
        directory = check_sample(samples, row)
        for backend in dict.fromkeys(targets):
            item = dict(case=row["case"], sample=row["directory"], backend=backend,
                        same=backend == row["backend"])
            try:
                item.update(replay(executable.resolve(), directory, backend, row))
            except (ValueError, OSError, RuntimeError, KeyError, ArithmeticError, subprocess.TimeoutExpired) as exc:
                item["error"] = str(exc)
            results.append(item)
            print(row["directory"], backend, item.get("error", item.get("normwise_backward_error")), flush=True)
    (output / "summary.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    passed = sum("error" not in item for item in results)
    print(f"Verified {passed}/{len(results)} solves from {len(records)} samples")
    return int(passed != len(results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--backend", action="append", default=[], help="additional binary64 solver (repeatable)")
    args = parser.parse_args()
    raise SystemExit(run(args.samples, args.executable, args.output, args.backend))
