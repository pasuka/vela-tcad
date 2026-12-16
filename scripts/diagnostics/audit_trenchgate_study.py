"""Compare experimental derivatives on indexed V-2024.03 TrenchGate BV Newton frames."""
import argparse
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.sparse import coo_matrix

from audit_sdevice_population import audit_load_line, check_scales, semiconductor_projection
from compare_sentaurus_debug_matrix import iterations, super_iterations, closure
from replay_sdevice_dd import collapse_terminal


def read(path, index):
    offsets = [int(line.split(":")[0]) for line in Path(str(path)+".idx").read_text().splitlines()]
    offsets.append(path.stat().st_size)
    with path.open("rb") as f:
        f.seek(offsets[index])
        return f.read(offsets[index+1]-offsets[index]).decode("ascii")


def load(args, index, contact):
    frame, = iterations(io.StringIO(read(args.data/"debug", index)))
    packed, = super_iterations(read(args.data/"super.debug", index))
    full, details = collapse_terminal(frame, packed, contact["node_ids"])
    defects = closure(full)
    if max(s["J_SOL_minus_RHS1_relative"] for s in defects.values()) > 1e-6:
        raise ValueError(f"native closure failed {defects}")
    return full, details


def summarize(ref, cases, locations):
    e = abs(cases-ref)
    nz = ref != 0
    worst = np.argmax(e, axis=1)
    norm = np.linalg.norm(ref)
    return dict(max_abs=e.max(axis=1).tolist(), worst=locations[worst].tolist(),
                nnz_native=int(sum(nz)), nnz_vela=np.count_nonzero(cases, axis=1).tolist(),
                max_rel_nonzero=(e[:, nz]/abs(ref[nz])).max(axis=1).tolist() if nz.any() else None,
                p50_p95_p99=np.percentile(e, [50, 95, 99], axis=1).T.tolist(),
                norm_rel=(np.linalg.norm(e, axis=1)/norm).tolist() if norm else None,
                structural_delta=np.count_nonzero((cases != 0) != nz, axis=1).tolist())


def metrics(native, cases, keys, n, mesh):
    # Compare the union of nonzero entries in common coordinates. Divide out
    # row units and signs separately. Do not discard new fill in either matrix.
    union = sum((abs(m).sign() for m in [native, *cases])).tocoo()
    i, j = union.row, union.col
    row, col = keys[i]//n, keys[j]//n
    values = np.stack([np.asarray(m.tocsr()[i, j]).ravel()/m.diagonal()[i]
                       for m in [native, *cases]])
    err = values[1:]-values[0]
    out = {}
    for r in range(3):
        for c in range(3):
            t = (row == r) & (col == c)
            if not t.any():
                continue
            ref = values[0, t]
            locations = np.column_stack((keys[i[t]]%n, keys[j[t]]%n))
            block = summarize(ref, values[1:, t], locations)
            block["incident_cells"] = [[s["id"] for s in mesh["triangles"] if a in s["node_ids"]]
                                       for a, b in block["worst"]]
            block["edge_cells"] = [[s["id"] for s in mesh["triangles"] if a != b and
                                     a in s["node_ids"] and b in s["node_ids"]] for a, b in block["worst"]]
            out[f"{r}{c}"] = block
    # Compare only coefficients with a resolved response to the change.
    # The threshold is for sensitivity statistics only, never an acceptance test.
    comparisons = {}
    for a, b in [(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(1,2),(2,5),(2,6),(4,5),(5,6),(3,5)]:
        swing = abs(values[1+a]-values[1+b])
        mask = (row > 0) & (swing > 1e-8*np.maximum.reduce(
            [abs(values[0]), abs(values[a+1]), abs(values[b+1]), np.full(len(row), 1e-22)]))
        u, v = abs(err[a, mask]), abs(err[b, mask])
        size = swing[mask]
        comparisons[f"{a}{b}"] = dict(
            count=len(u), close_a=int(sum(u < 0.1*size)), close_b=int(sum(v < 0.1*size)),
            closer_a=int(sum(u < v)), closer_b=int(sum(v < u)),
            median=[float(np.median(z/size)) for z in (u, v)] if len(u) else [])
    return out, comparisons


def run(args, index, outer, original, mesh, contact, factors, resistance):
    full, details = load(args, index, contact)
    core = semiconductor_projection(full, original, mesh)
    anchor = (1, min(contact["node_ids"]))
    bias = full["variables"][anchor]*factors[0]
    n = len(mesh["nodes"])
    name = args.output/str(index)
    name.mkdir(parents=True, exist_ok=True)
    seed = name/"initial.tsv"
    var = core["variables"]
    with seed.open("w") as stream:
        for (b, i), v in var.items():
            print(b, i, v*factors[b], file=stream)
    keys = np.array([b*n+i for b, i in var])
    ix = dict(zip(var, range(len(var))))
    r, c, v = zip(*((ix[i], ix[j], x) for (i, j), x in core["matrix"].items()))
    ref = coo_matrix((v, (r, c)), shape=(len(keys),)*2).tocsr()
    rhs = np.array([core["rhs1"][k] for k in var])/ref.diagonal()
    expected = np.array([v*factors[b] for (b, _), v in var.items()])
    result = dict(index=index, loop=full["loop"], inner_V=bias, outer_V=outer,
                  packed=details, scales=factors, terminal=[], rhs_relative=[], raw_rhs_equal=True)
    cases, vectors = [], []
    for mode in range(7):
        with tempfile.TemporaryDirectory(dir=name) as temp:
            folder = Path(temp)/"probe"
            subprocess.run([args.probe, args.deck, args.seed, contact["name"], str(bias), seed, folder],
                           env=dict(os.environ, VELA_STUDY_REPLAY="1", VELA_STUDY_J=str(mode)), check=True)
            rows = np.loadtxt(folder/"rows.csv", delimiter=",", skiprows=1)
            np.testing.assert_array_equal(rows[:, 0], np.arange(3*n))
            np.testing.assert_allclose(rows[keys, 1], expected, rtol=1e-12, atol=1e-23)
            if not mode:
                baseline = rows
                scale = []
                for block in range(3):
                    ratios = [rows[j, 2]/var[k] for j, k in zip(keys, var) if k[0] == block and var[k]]
                    scale.append(float(np.median(ratios)))
                    np.testing.assert_allclose(ratios, scale[-1], rtol=1e-11, atol=0)
                result["columns"] = scale
            else:
                np.testing.assert_array_equal(rows, baseline)
            i, j, x = np.loadtxt(folder/"matrix.csv", delimiter=",", skiprows=1, unpack=True)
            matrix = coo_matrix((x*np.array(scale)[j.astype(int)//n], (i, j)), shape=(3*n,)*2).tocsr()
            common = matrix[keys, :][:, keys]
            cases.append(common)
            vectors.append(rows[keys, 3]/common.diagonal())
            delta = vectors[-1]-rhs
            result["rhs_relative"].append([float(np.linalg.norm(delta[keys//n == b])/
                                                max(np.linalg.norm(rhs[keys//n == b]), 1e-300))
                                           for b in range(3)])
            if outer is not None:
                result["terminal"].append(audit_load_line(full, anchor, core, mesh, original, result,
                                                         folder, bias, outer, resistance))
    result["blocks"], result["sensitivity"] = metrics(ref, cases, keys, n, mesh)
    result["rhs"] = [summarize(rhs[keys//n == b], np.stack(vectors)[:, keys//n == b], keys[keys//n == b]%n)
                     for b in range(3)]
    (name/"summary.json").write_text(json.dumps(result, allow_nan=False, indent=2))
    print(index, bias, [(k, v["close_a"], v["close_b"]) for k, v in result["sensitivity"].items()
                        if k in ("02", "03", "05", "25", "56")], flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "zero_dat", "original", "deck", "seed", "probe", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("frames", nargs="+", help="frame index, optionally followed by :outer_V")
    args = ap.parse_args()
    original = json.loads(args.original.read_text())
    mesh = json.loads((args.deck.parent/"mesh.json").read_text())
    contact, = [c for c in original["contacts"] if c["name"] == "drain"]
    resistance = json.loads(args.deck.read_text())["sweep"]["external_circuit"]["resistance_ohm_um"]
    frame, _ = load(args, 7, contact)
    silicon = dict(frame, names=["ElectrostaticPotential", "eDensity", "hDensity"],
                   variables={({0: 0, 2: 1, 3: 2}[b], i): v for (b, i), v in frame["variables"].items() if b != 1})
    factors = check_scales(silicon, original, args.zero_dat)
    for item in args.frames:
        index, _, outer = item.partition(":")
        run(args, int(index), float(outer) if outer else None, original, mesh, contact, factors, resistance)


if __name__ == "__main__":
    main()
