"""Replay the final recorded sd-sim stage and check one actual linear solve per command."""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal, localcontext
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

from compare_sdevice_baselines import resolve_bindings
from sdevice_baseline import digest, read


# Preserve only numerical controls. Paths and library selection belong to the
# host running the replay.
THREAD_CONTROLS = ("VELA_LINEAR_THREADS", "MKL_THREADING_LAYER", "MKL_CBWR", "MKL_DYNAMIC", "OMP_DYNAMIC")
REPLAY_CONTROLS = (*THREAD_CONTROLS, "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def verify(directory):
    """Check matrix structure and normwise backward error without rounding long doubles to float."""
    info = read(directory / "sample.json")
    n = info["rows"]
    if info["mantissa_bits"] not in (53, 64, 113) or n <= 0 or info["coordinates"] != "linear_solver_input" or not info["backend"]:
        raise ValueError("invalid linear system metadata")
    # Older archived samples only describe the input coordinates. Never
    # infer a wider solve from a stage label (mixed stages are legal).
    if "precision_mode" in info or "backend_mantissa_bits" in info:
        bits = info["mantissa_bits"]
        working = info.get("backend_mantissa_bits")
        promoted = info["backend"] in ("sparselu_long_double", "sparselu_eliminated_long_double")
        extended = info["backend"] == "extended_sparselu"
        if (type(working) is not int or working not in (53, 64, 113)
                or info.get("precision_mode") != ("promoted" if promoted else "native")
                or (working <= bits if promoted else working != bits)
                or (bits <= 53 if extended else bits != 53)):
            raise ValueError("inconsistent backend precision")
    with localcontext() as context:
        context.prec = 50
        with (directory / "vectors.csv").open(newline="", encoding="ascii") as stream:
            rows = csv.reader(stream)
            if next(rows) != ["rhs", "direction"]:
                raise ValueError("invalid vector header")
            vectors = [(Decimal(b), Decimal(x)) for b, x in rows]
        if len(vectors) != n or not all(v.is_finite() for row in vectors for v in row):
            raise ValueError("invalid vectors")
        rhs, x = zip(*vectors)
        defect = [-b for b in rhs]
        component_scale = list(map(abs, rhs))
        row_sum = [Decimal(0)] * n
        populated_columns = bytearray(n)
        with (directory / "matrix.mtx").open(encoding="ascii") as stream:
            if stream.readline().strip() != "%%MatrixMarket matrix coordinate real general":
                raise ValueError("invalid Matrix Market header")
            if list(map(int, stream.readline().split())) != [n, n, info["nnz"]]:
                raise ValueError("shape mismatch")
            previous = (0, 0)
            count = 0
            for line in stream:
                i, j, a = line.split()
                i, j, a = int(i), int(j), Decimal(a)
                if not (1 <= i <= n and 1 <= j <= n and (j, i) > previous and a.is_finite()):
                    raise ValueError("invalid or duplicate matrix entry")
                previous = j, i
                count += 1
                product = a * x[j-1]
                defect[i-1] += product
                component_scale[i-1] += abs(product)
                row_sum[i-1] += abs(a)
                if a:
                    populated_columns[j-1] = 1
        if count != info["nnz"] or not all(row_sum) or not all(populated_columns):
            raise ValueError("missing entries or empty row or column")
        scale = max(row_sum) * max(map(abs, x)) + max(map(abs, rhs))
        absolute = max(map(abs, defect))
        error = absolute / scale if scale else Decimal(0)
        # Report separately: row-wise cancellation can be hidden by the
        # largest coefficient elsewhere in a coupled device matrix.
        component = [abs(r) / s if s else Decimal(0)
                     for r, s in zip(defect, component_scale)]
        worst = max(range(n), key=component.__getitem__)
        return {**info, "backward_error": str(error), "absolute_residual_inf": str(absolute),
                "componentwise_backward_error": str(component[worst]), "worst_row_1based": worst+1,
                "matrix": digest(directory / "matrix.mtx"),
                "vectors": digest(directory / "vectors.csv")}


def local_file(root, name):
    path = root / name
    if Path(name).name != name or not path.is_file() or path.is_symlink():
        raise ValueError(f"expected a local archived input: {name}")
    return path


def input_digest(path):
    # HDF5 container timestamps can change while all saved state values agree.
    if path.suffix != ".h5":
        return digest(path)
    import hashlib
    import h5py
    datasets = {}

    def collect(key, item):
        if isinstance(item, h5py.Dataset):
            if item.dtype.kind not in "fiu" or item.shape is None:
                raise ValueError(f"unsupported state dataset {key}")
            datasets[key] = [item.dtype.str, item.shape, hashlib.sha256(item[...].tobytes()).hexdigest()]

    with h5py.File(path, "r") as archive:
        archive.visititems(collect)
    if not datasets:
        raise ValueError("missing state datasets")
    return hashlib.sha256(json.dumps(datasets, sort_keys=True).encode()).hexdigest()


def replay(path, build, output):
    record = read(path)
    root = path.parent
    stage = record["stages"][-1]
    entry = read(root / "stage_plan.json")["stages"][stage["index"]]
    deck = local_file(root, entry["deck"])
    if record["exit_code"] or digest(deck) != stage["deck_sha256"]:
        raise ValueError("unsuccessful recording or deck hash mismatch")
    config = read(deck)
    if (root / "slot_ialmob_binding.json").is_file():
        bindings = read(root / "slot_ialmob_binding.json")["inputs"]
        resolve_bindings(root, stage, deck.name, bindings)
        for role in ("geometry_file", "avalanche_geometry_file", "transport_couples"):
            if role in bindings and digest(Path(bindings[role]["path"])) != bindings[role]["sha256"]:
                raise ValueError(f"changed bound input: {role}")
    precision = stage["reported_arithmetic_precision"]
    if precision not in ("double", "extended80"):
        raise ValueError(f"unsupported stage precision {precision}")
    runner = build / ("vela_example_runner_extended80" if precision == "extended80" else "vela_example_runner")
    mesh = local_file(root, config["mesh_file"])
    nodes = len(read(mesh)["nodes"])
    # Ignore scalar initialization solves for DD. Affine constraints may already
    # have been eliminated, so testing for exactly 3*N would miss valid systems.
    scalar = config["solver"]["method"] == "poisson_only" or stage["kind"] == "equilibrium"
    minimum = 1 if scalar else nodes + 1
    env = os.environ.copy()
    env.pop("VELA_LINEAR_SOLVER", None)
    if record["linear_solver_override"]:
        env["VELA_LINEAR_SOLVER"] = record["linear_solver_override"]
    env["OMP_NUM_THREADS"] = env["MKL_NUM_THREADS"] = env["OPENBLAS_NUM_THREADS"] = "1"
    env["VELA_LINEAR_THREADS"] = "1"
    settings = root / "numerical_environment.json"
    if settings.is_file():
        recorded = read(settings)
        for name in THREAD_CONTROLS:
            if recorded.get(name) is None:
                env.pop(name, None)
            else:
                env[name] = recorded[name]
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        work = Path(temp)
        files = [deck, mesh]
        for name in (config.get("materials_file"), config.get("node_doping_file"),
                     config["sweep"].get("initial_state_file")):
            if name:
                files.append(local_file(root, name))
        for source in files:
            shutil.copyfile(source, work / source.name)
        result = subprocess.run([str(runner), "--config", deck.name, "--sample-linear-system",
                                 str(output), str(minimum)], cwd=work, env=env,
                                text=True, capture_output=True, timeout=600)
        if result.returncode or '"linear_system_sample":true' not in result.stdout:
            raise RuntimeError((result.stderr or result.stdout)[-700:] or f"exit {result.returncode}")
    sample = verify(output)
    if "precision_mode" not in sample:
        raise ValueError("missing backend precision in replay")
    if sample["rows"] < minimum:
        raise ValueError("sample smaller than requested")
    return {**sample, "kind": stage["kind"], "min_rows": minimum,
            "replay_environment": {name: env.get(name) for name in REPLAY_CONTROLS},
            "effective_deck": stage.get("bound_deck_sha256", stage["deck_sha256"]),
            "stage": stage["index"], "stage_precision": precision, "nodes": nodes,
            "method": config["solver"]["method"], "deck_sha256": stage["deck_sha256"],
            "input_hashes": {f.name: input_digest(f) for f in files if f != deck}}


def identity(path):
    record = read(path)
    key = [path.parents[1].name, record["inputs"], record["constants"], record["linear_solver_override"]]
    return json.dumps(key, sort_keys=True)


def run(args):
    args.output.mkdir(parents=True, exist_ok=False)
    reference = {}
    if args.reference:
        for row in read(args.reference):
            if "error" in row or row["key"] in reference:
                raise ValueError("incomplete or duplicate reference")
            reference[row["key"]] = row
    summary = []
    seen = set()
    for path in sorted(args.evidence.glob("*/*/baseline.json")):
        key = identity(path)
        if key in seen:
            raise ValueError("duplicate command")
        seen.add(key)
        row = {"case": path.parents[1].name, "key": key, "directory": f"sample-{len(summary):03}"}
        try:
            row.update(replay(path, args.build.resolve(), (args.output / row["directory"]).resolve()))
            if Decimal(row["backward_error"]) > args.tolerance:
                raise ValueError("normwise backward error exceeds tolerance")
            if args.reference:
                fields = ("stage", "kind", "min_rows", "effective_deck", "stage_precision", "method", "backend", "mantissa_bits", "coordinates",
                          "nodes", "rows", "nnz", "matrix", "vectors", "input_hashes")
                if "precision_mode" in reference[key] or "backend_mantissa_bits" in reference[key]:
                    fields += ("precision_mode", "backend_mantissa_bits")
                if "replay_environment" in reference[key]:
                    fields += ("replay_environment",)
                differences = [k for k in fields if reference[key][k] != row[k]]
                if differences:
                    raise ValueError(f"sample mismatch: {differences}")
        except (ValueError, RuntimeError, OSError, KeyError, ArithmeticError, StopIteration,
                subprocess.TimeoutExpired) as exc:
            row["error"] = str(exc)
        print(row["directory"], row["case"], row.get("error", row.get("backward_error")), flush=True)
        summary.append(row)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    ok = sum("error" not in r for r in summary)
    print(f"Verified {ok}/{len(summary)} final-stage samples")
    return int(not summary or ok != len(summary) or (args.reference is not None and seen != reference.keys()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--tolerance", type=Decimal, default=Decimal("1e-10"))
    args = parser.parse_args()
    if not args.tolerance.is_finite() or args.tolerance < 0:
        parser.error("expected a finite nonnegative tolerance")
    raise SystemExit(run(args))
