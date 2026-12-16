"""Replay labeled three-variable sdevice -d iterations via linear_solver_replay.

Only the printed system is replayed. The native variables and RHS are kept
in their native scaled coordinates. Padding is decoupled and has zero update.
"""
import argparse
import json
from pathlib import Path
import struct
import subprocess

import numpy as np

from compare_sentaurus_debug_matrix import closure, iterations, super_closure, super_iterations


def packed_matrices(path):
    # Avoid loading a multi-GB numerical trace for a handful of iterations.
    with path.open() as stream:
        chunk = []
        for line in stream:
            if line.startswith("new matrix:") and chunk:
                yield "".join(chunk)
                chunk.clear()
            chunk.append(line)
        if chunk:
            yield "".join(chunk)


def collapse_terminal(frame, packed, terminal_nodes):
    """Use the solver's actual bordered system, validating the label map against SOL."""
    if frame["names"] != ["ElectrostaticPotential", "QuasiFermiPotential", "eDensity", "hDensity"]:
        raise ValueError("expected one metal QF block")
    aliases = {(1, i) for i in terminal_nodes}
    if not aliases or not aliases <= frame["variables"].keys():
        raise ValueError("missing terminal QF entries")
    anchor = min(aliases)
    keys = sorted(frame["variables"].keys() - (aliases - {anchor}))
    if len(keys) != len(packed["rhs"]):
        raise ValueError("unexplained difference between labeled and packed dimensions")
    solution = dict(zip(keys, packed["solution"]))
    # Native text reports fewer digits in labeled SOL. Check every entry,
    # including duplicate copies of the common contact potential.
    expected = np.asarray([frame["solution"][k] for k in frame["variables"]])
    got = np.asarray([solution[anchor if k in aliases else k] for k in frame["variables"]])
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=0)
    check = super_closure(packed)
    check.update(aliased_nodes=len(aliases), terminal_row=keys.index(anchor),
                 terminal_diagonal=packed["matrix"][keys.index(anchor), keys.index(anchor)],
                 terminal_rhs=packed["rhs"][keys.index(anchor)],
                 terminal_solution=solution[anchor], max_abs_sol_delta=float(max(abs(expected-got))))
    rhs = dict(zip(keys, packed["rhs"]))
    result = dict(names=frame["names"], loop=frame["loop"],
                  variables={k: frame["variables"][k] for k in keys},
                  matrix={(keys[i], keys[j]): x for (i, j), x in packed["matrix"].items() if x},
                  solution=solution, rhs1=rhs, rhs2=rhs)
    return result, check


def capture(frame, path, index):
    primary = ["ElectrostaticPotential", "eDensity", "hDensity"]
    names = frame["names"]
    if sorted(names) not in (sorted(primary), sorted(primary + ["QuasiFermiPotential"])):
        raise ValueError("expected potential and two density blocks")
    check = closure(frame)
    if any(v["J_SOL_minus_RHS1_relative"] > 1e-6 for v in check.values()):
        raise ValueError(f"cannot verify J SOL = RHS1 for frame {index}: {check}")
    # The replay driver reports three equal slices. Place metal QF rows
    # after the potential block in slice zero. Keep every cross term.
    size = max(check[primary[0]]["rows"] + check.get("QuasiFermiPotential", {}).get("rows", 0),
               *(check[name]["rows"] for name in primary[1:]))
    rows = {}
    entries = []
    for block, name in enumerate(primary):
        keys = sorted(k for k in frame["variables"] if names[k[0]] == name)
        if block == 0:
            keys.extend(sorted(k for k in frame["variables"] if names[k[0]] == "QuasiFermiPotential"))
        for offset, key in enumerate(keys):
            rows[key] = block * size + offset
        for offset in range(len(keys), size):
            row = block * size + offset
            entries.append((row, row, 1.0))
    counts = np.zeros((len(check), len(check)), dtype=int)
    for (r, c), value in frame["matrix"].items():
        if value:
            entries.append((rows[c], rows[r], value))
            counts[r[0], c[0]] += 1
    entries.sort()
    n = 3 * size
    columns, inner, values = zip(*entries)
    outer = np.r_[0, np.cumsum(np.bincount(columns, minlength=n))]
    with path.open("xb") as f:
        f.write(struct.pack("<8s5Q", b"VELALU02", index, frame["loop"], n, n, len(entries)))
        for a, dtype in ((outer, "<i4"), (inner, "<i4"), (values, "<f8")):
            f.write(np.asarray(a, dtype=dtype).tobytes())
        for name in ("rhs1", "solution"):
            vector = np.zeros(n, dtype="<f8")
            for key, row in rows.items():
                vector[row] = frame[name][key]
            f.write(struct.pack("<Q", n))
            f.write(vector.tobytes())
    return dict(index=index, loop=frame["loop"], order=frame["names"], nnz=counts.tolist(), blocks=check,
                padding=n-len(rows), file=path.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("debug", type=Path)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--limit", type=int, default=6)
    parser.add_argument("--super-debug", type=Path, help="native packed matrix trace for a series contact")
    parser.add_argument("--mesh", type=Path, help="original mesh before ideal-metal projection")
    parser.add_argument("--terminal", default="drain")
    args = parser.parse_args()
    if args.limit < 1 or bool(args.super_debug) != bool(args.mesh):
        parser.error("use a positive limit and supply --super-debug and --mesh together")
    if args.super_debug:
        mesh = json.loads(args.mesh.read_text())
        contact, = [c for c in mesh["contacts"] if c["name"] == args.terminal]
        packed = packed_matrices(args.super_debug)
    args.output.mkdir(parents=True, exist_ok=False)
    records = []
    with args.debug.open() as f:
        for index, frame in enumerate(iterations(f)):
            if args.super_debug:
                chunk = next(packed)
            if "hDensity" not in frame["names"]:
                continue
            path = args.output / f"system-{index}.bin"
            if args.super_debug:
                system, = super_iterations(chunk)
                frame, details = collapse_terminal(frame, system, contact["node_ids"])
                del system
            record = capture(frame, path, index)
            if args.super_debug:
                record["packed"] = details
                for block in record["blocks"].values():
                    block.pop("rhs2_l1", None)  # Packed data contains only the solver RHS.
            records.append(record)
            if len(records) == args.limit:
                break
    if not records:
        parser.error("no coupled DD systems")
    (args.output / "native.json").write_text(json.dumps(records, indent=2, allow_nan=False))
    subprocess.run([args.solver.resolve(), "umfpack", "replay.json",
                    *(r["file"] for r in records)], cwd=args.output, check=True)


if __name__ == "__main__":
    main()
