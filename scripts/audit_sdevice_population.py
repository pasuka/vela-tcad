"""Reassemble a labeled sdevice -d DD frame after checking native scales.

The native diagonal and Vela diagonal are divided out independently, including
their signs. Report their ratios separately. This compares Newton equations,
not an unscaled Jacobian. Eliminated carriers are supplied by the seed.
"""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from compare_sentaurus_debug_matrix import closure, iterations
from compare_sentaurus_tdr_tdx import iter_dat_datasets


def compare(ref, got):
    keys = sorted(ref.keys() | got.keys())
    if not keys:
        return {"nnz": [0, 0]}
    a = np.array([ref.get(k, 0.) for k in keys])
    b = np.array([got.get(k, 0.) for k in keys])
    err = abs(a-b)
    nonzero = a != 0
    rel = err[nonzero]/abs(a[nonzero])
    return dict(nnz=[int(np.count_nonzero(x)) for x in (a, b)],
                structure_delta=int(np.count_nonzero(nonzero != (b != 0))),
                max_abs=float(max(err)), worst=keys[err.argmax()],
                p50_p95_p99=np.percentile(err, [50, 95, 99]).tolist(),
                max_rel_nonzero=float(max(rel)) if len(rel) else None,
                norm_rel=float(np.linalg.norm(err)/np.linalg.norm(a)) if nonzero.any() else None)


def check_scales(frame, mesh, dat):
    silicon = [r for r in mesh["regions"] if r["material"] == "Si"]
    if len(silicon) != 1:
        raise ValueError("one silicon region required")
    si = silicon[0]
    ids = sorted({n for c in si["cell_ids"] for n in mesh["triangles"][c]["node_ids"]})
    fields = {k: v["values"] for k, v in iter_dat_datasets(dat) if v["regions"] == [si["name"]]}
    factors = []
    for block, name in enumerate(frame["names"]):
        ratios = [fields[name][j]/frame["variables"][block, i] for j, i in enumerate(ids)
                  if frame["variables"].get((block, i), 0)]
        factors.append(float(np.median(ratios)))
        np.testing.assert_allclose(ratios, factors[-1], atol=0, rtol=1e-10)
    return factors


def audit(frame, factors, folder, mesh):
    n = len(mesh["nodes"])
    var = frame["variables"]
    rows = np.loadtxt(folder/"rows.csv", delimiter=",", skiprows=1)
    np.testing.assert_array_equal(rows[:, 0], np.arange(n*3))
    idx = {b*n+i: (b, i) for b, i in var}
    x = np.array([var[k]*factors[k[0]] for k in idx.values()])
    state = rows[list(idx), 1]
    np.testing.assert_allclose(state, x, rtol=1e-12, atol=1e-23)
    # Map Vela columns to native coordinates before normalizing rows.
    scale = []
    for b in range(3):
        ratios = [rows[j, 2]/var[k] for j, k in idx.items() if k[0] == b and var[k]]
        scale.append(float(np.median(ratios)))
        np.testing.assert_allclose(ratios, scale[-1], rtol=1e-11, atol=0)
    vm = {(idx[int(i)], idx[int(j)]): v*scale[idx[int(j)][0]]
          for i, j, v in np.loadtxt(folder/"matrix.csv", delimiter=",", skiprows=1)
          if i in idx and j in idx}
    nm = frame["matrix"]
    # Both systems retain potential rows at contacts. Missing density rows
    # and their columns are removed on the Vela side before comparison.
    diag = [{k: mat[k, k] for k in var} for mat in (nm, vm)]
    result = {"max_state_abs": float(max(abs(state-x))), "columns": scale,
              "row_ratio_p05_p50_p95": {}, "blocks": {}, "rhs": {}}
    for r in range(3):
        ratio = [diag[1][k]/diag[0][k] for k in var if k[0] == r]
        result["row_ratio_p05_p50_p95"][r] = np.percentile(ratio, [5, 50, 95]).tolist()
        result["rhs"][r] = compare(
            {i: v/diag[0][b, i] for (b, i), v in frame["rhs1"].items() if b == r},
            {i: rows[j, 3]/diag[1][b, i] for j, (b, i) in idx.items() if b == r})
        for c in range(3):
            pair = [{(i, j): v/d[b, i] for ((b, i), (c0, j)), v in mat.items()
                     if b == r and c0 == c and v} for mat, d in zip((nm, vm), diag)]
            block = compare(*pair)
            if "worst" in block:
                i, j = block["worst"]
                block["row_cells"] = [t["id"] for t in mesh["triangles"] if i in t["node_ids"]]
                block["edge_cells"] = [t["id"] for t in mesh["triangles"]
                                       if i != j and {i, j} <= set(t["node_ids"])]
            result["blocks"][f"{r}{c}"] = block
    return result


def semiconductor_projection(frame, original, reduced):
    # Use the sorted active-node map employed by ideal_metal.project.
    keep = sorted({i for t in original["triangles"]
                   if original["regions"][t["region_id"]]["material"] != "Aluminum"
                   for i in t["node_ids"]})
    for j, old in enumerate(keep):
        for axis in ("x", "y"):
            if original["nodes"][old][axis] != reduced["nodes"][j][axis]:
                raise ValueError("projected node order differs")
    if len(keep) != len(reduced["nodes"]):
        raise ValueError("projected node count differs")
    renumber = dict(zip(keep, range(len(keep))))
    mapping = {(b, i): (u, renumber[i]) for b, i in frame["variables"]
               if (u := {0: 0, 2: 1, 3: 2}.get(b)) is not None and i in renumber}
    core = {name: {mapping[k]: v for k, v in frame[name].items() if k in mapping}
            for name in ("variables", "rhs1")}
    core["matrix"] = {(mapping[i], mapping[j]): v for (i, j), v in frame["matrix"].items()
                      if i in mapping and j in mapping}
    core["names"] = [frame["names"][b] for b in (0, 2, 3)]
    return core


def audit_load_line(packed, anchor, core, mesh, original, result, folder, inner, outer, resistance):
    """Compare the contact equation and column in native Unit coordinates.

    Eliminate duplicate QF copies using the validated solver matrix. Keep the
    other metal unknowns out of the common submatrix and report omitted terms.
    """
    keep = sorted({i for t in original["triangles"]
                   if original["regions"][t["region_id"]]["material"] != "Aluminum"
                   for i in t["node_ids"]})
    n = len(mesh["nodes"])
    mapped = {(b, i): (u, keep[i]) for (b, i) in core["variables"]
              for u in [{0: 0, 1: 2, 2: 3}[b]]}
    matrix = packed["matrix"]
    diagonal = matrix[anchor, anchor]
    native_row = {k: matrix.get((anchor, old), 0.)/diagonal for k, old in mapped.items()}
    native_column = {k: matrix.get((old, anchor), 0.)/matrix[old, old] for k, old in mapped.items()}
    native_rhs = packed["rhs1"][anchor]/diagonal
    common = set(mapped.values()) | {anchor}
    border = dict(outer_V=outer, inner_V=inner, resistance_ohm_um=resistance, native_rhs=native_rhs,
                  omitted_row_nnz=sum(i == anchor and j not in common for i, j in matrix),
                  omitted_column_nnz=sum(j == anchor and i not in common for i, j in matrix))
    triplets = np.loadtxt(folder/"matrix.csv", delimiter=",", skiprows=1)
    diag = {int(i): v for i, j, v in triplets if i == j}
    vt = result["scales"][0]
    for mode in ("well", "direct"):
        data = np.loadtxt(folder/f"{mode}.csv", delimiter=",", skiprows=1)
        np.testing.assert_array_equal(data[:-1, 0], np.arange(3*n))
        current, slope = data[-1, 1:]
        den = (1 + resistance*slope)*vt
        row = {(b, i): data[b*n+i, 2]*resistance*result["columns"][b]/den for b, i in mapped}
        col = {(b, i): data[b*n+i, 1]*vt/diag[b*n+i] for b, i in mapped}
        rhs = (outer-inner-resistance*current)/den
        border[mode] = dict(row=compare(native_row, row), column=compare(native_column, col),
                            current_A_per_um=current, normalized_rhs=rhs, rhs_error=rhs-native_rhs)
    return border


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("debug", "newton_plot_dat", "deck", "seed", "probe", "out"):
        ap.add_argument(arg, type=Path)
    ap.add_argument("--projected-from", type=Path)
    ap.add_argument("--contact", default="anode")
    ap.add_argument("--frames", nargs="+", required=True, help="index:bias_V ...")
    ap.add_argument("--super-debug", type=Path,
                    help="series-resistor packed trace. Frame biases then specify outer voltages")
    args = ap.parse_args()
    if args.super_debug:
        from replay_sdevice_dd import collapse_terminal, packed_matrices, super_iterations
        if not args.projected_from:
            ap.error("the load-line audit requires the pre-projection mesh")
        original = json.loads(args.projected_from.read_text())
        contact, = [c for c in original["contacts"] if c["name"] == args.contact]
        circuit = json.loads(args.deck.read_text())["sweep"]["external_circuit"]
        resistance = circuit["resistance_ohm_um"]
        packed = packed_matrices(args.super_debug)
    mesh = json.loads((args.deck.parent/"mesh.json").read_text())
    selected = {int(f.split(":")[0]): float(f.split(":")[1]) for f in args.frames}
    args.out.mkdir(parents=True, exist_ok=False)
    with args.debug.open() as f:
        for index, frame in enumerate(iterations(f)):
            if args.super_debug:
                chunk = next(packed)
            if index not in selected:
                continue
            if args.super_debug:
                system, = super_iterations(chunk)
                full, details = collapse_terminal(frame, system, contact["node_ids"])
                del system
                frame = full
            if max(s["J_SOL_minus_RHS1_relative"] for s in closure(frame).values()) > 1e-6:
                raise ValueError("native closure failed")
            if args.projected_from:
                if frame["names"] != ["ElectrostaticPotential", "QuasiFermiPotential", "eDensity", "hDensity"]:
                    raise ValueError("unexpected metal variable order")
                original = json.loads(args.projected_from.read_text())
                if index == min(selected):
                    silicon = dict(frame, names=["ElectrostaticPotential", "eDensity", "hDensity"],
                                   variables={({0: 0, 2: 1, 3: 2}[b], i): v
                                              for (b, i), v in frame["variables"].items() if b != 1})
                    factors = check_scales(silicon, original, args.newton_plot_dat)
                frame = semiconductor_projection(frame, original, mesh)
            elif frame["names"] != ["ElectrostaticPotential", "eDensity", "hDensity"]:
                raise ValueError("requires exactly three DD blocks")
            elif index == min(selected):
                factors = check_scales(frame, mesh, args.newton_plot_dat)
            bias = selected[index]
            if args.super_debug:
                anchor = (1, min(contact["node_ids"]))
                bias = full["variables"][anchor]*factors[0]
            path = args.out/f"{index}.tsv"
            with path.open("w") as stream:
                for (b, i), v in frame["variables"].items():
                    print(b, i, v*factors[b], file=stream)
            folder = args.out/str(index)
            subprocess.run([args.probe.resolve(), args.deck.resolve(), args.seed.resolve(), args.contact,
                            str(bias), path.resolve(), folder.resolve()], check=True)
            result = audit(frame, factors, folder, mesh)
            result.update(projected=bool(args.projected_from), scales=factors, index=index, bias_V=bias)
            if args.super_debug:
                result["terminal"] = audit_load_line(full, anchor, frame, mesh, original, result, folder,
                                                     bias, selected[index], resistance)
                result["packed"] = details
            (folder/"audit.json").write_text(json.dumps(result, allow_nan=False, indent=2))
            if index == max(selected):
                break
    if any(not (args.out/str(k)/"audit.json").exists() for k in selected):
        raise ValueError("missing requested frames")


if __name__ == "__main__":
    main()
