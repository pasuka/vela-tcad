"""Compare reduced native and frozen Vela density systems for BVMethods pp5.

Use the pre-update state and RHS1. Exclude the single reduced circuit DOF
without taking a Schur complement. All output coefficients use Vela's packed
coordinates. No normalization is estimated from the matrix being compared.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

# U-2022.12 at 300 K, Vela Unit coordinates, unscaled continuity rows.
VT = 0.025851995266484913
NATIVE_CM3 = 1.4824351e10
D0 = 1417.0 * VT
C0 = 5.09e20
CARRIER_FACTOR = NATIVE_CM3 * 1e4 / (C0 * D0)
LABELS = {0: "psi", 2: "n", 3: "p"}


def rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def finite(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("Nonfinite input")
    return value


def matrix(path, order):
    with path.open(encoding="ascii") as stream:
        if stream.readline().strip() != "%%MatrixMarket matrix coordinate real general":
            raise ValueError("Expected general coordinate Matrix Market data")
        n, m, count = map(int, stream.readline().split())
        if n != m or n != len(order) or count <= 0:
            raise ValueError("Invalid matrix dimensions")
        data = {}
        for line in stream:
            i, j, value = line.split()
            i, j = int(i), int(j)
            if not (1 <= i <= n and 1 <= j <= n):
                raise ValueError("Invalid matrix index")
            key = order[i-1], order[j-1]
            if key in data:
                raise ValueError("Duplicate matrix entry")
            data[key] = finite(value)
        if len(data) != count:
            raise ValueError("Incomplete matrix")
        return {k: v for k, v in data.items() if v}


def map_rows(native, vela, nodes):
    if len(vela) != 3 * nodes or any(int(r["index"]) != i for i, r in enumerate(vela)):
        raise ValueError("Expected three ordered Vela blocks")
    if "column_scale" in vela[0]:
        raise ValueError("Compensated columns require a separate transform")
    order = []
    errors = {b: 0.0 for b in LABELS}
    for i, r in enumerate(native, 1):
        b, node = int(r["block"]), int(r["node"])
        if int(r["row"]) != i:
            raise ValueError("Invalid native row order")
        if (b, node) == (1, -1):
            order.append(-1)
            continue
        if b not in LABELS or not 0 <= node < nodes:
            raise ValueError("Unknown native coordinate")
        idx = {0: 0, 2: nodes, 3: 2 * nodes}[b] + node
        order.append(idx)
        ref = finite(r["var_before"])
        packed = finite(vela[idx]["packed"])
        if b and ref <= 0:
            raise ValueError("Expected positive density")
        error = abs(packed / NATIVE_CM3 / ref - 1) if b else abs(packed - ref) * VT
        errors[b] = max(errors[b], error)
    if len(set(order)) != len(order) or order.count(-1) != 1:
        raise ValueError("Expected unique DOFs and exactly one reduced circuit row")
    if set(range(nodes)) - set(order) or not any(i >= nodes for i in order):
        raise ValueError("Incomplete device blocks")
    if {i-nodes for i in order if nodes <= i < 2*nodes} != {i-2*nodes for i in order if i >= 2*nodes}:
        raise ValueError("Carrier supports differ")
    if max(errors.values()) > 1e-13:
        raise ValueError(f"Frozen state differs from native pre-update state: {errors}")
    return order, {LABELS[b]: v for b, v in errors.items()}


def linear_defect(native, order, coefficients):
    """Check the pairing, including the native circuit equation, before restriction."""
    direction = {i: finite(r["direction"]) for i, r in zip(order, native)}
    products = {i: [] for i in order}
    for (i, j), value in coefficients.items():
        products[i].append(value * direction[j])
    defects, scales = [], []
    for i, r in zip(order, native):
        rhs = finite(r["rhs_before"])
        defects.append(abs(math.fsum(products[i]) - rhs))
        scales.append(math.fsum(map(abs, products[i])) + abs(rhs))
    total = math.fsum(scales)
    if total == 0 or math.fsum(defects) > 1e-10 * total:
        raise ValueError("Unverified native matrix, direction or RHS1 pairing")
    return math.fsum(defects) / total


def closure(terms, vectors, common, n):
    """Sum the active equations and independently close contact flux and source."""
    if len(terms) != n or any(int(t["node_id"]) != i for i, t in enumerate(terms)):
        raise ValueError("Expected ordered per-node carrier terms")
    result = {}
    for block, name in enumerate(("electron", "hole"), 1):
        offset = block * n
        active, contact, source, rhs = [], [], [], []
        for i, t in enumerate(terms):
            def term(key):
                return finite(t[name + "_" + key])

            if term("continuity_active") != int(i + offset in common):
                raise ValueError("Continuity support differs from the native free nodes")
            if i + offset in common:
                value = finite(vectors[i + offset]["rhs"])
                if value != -term("residual") or term("gauge") != 0:
                    raise ValueError("Expected solved terms from the same ungauged system")
                active.append(i)
                rhs.append(value)
                source.extend([term("recombination"), term("impact")])
                contact.append(-term("boundary"))
            else:
                contact.append(term("flux"))
        net, integrated = math.fsum(contact), math.fsum(source)
        mismatch = net - integrated
        scale = max(abs(net), abs(integrated))
        result[name] = dict(active_rows=len(active), contact=net, integrated_source=integrated,
                            mismatch=mismatch, rhs_sum=math.fsum(rhs),
                            balance_defect=mismatch-math.fsum(rhs),
                            contact_abs_sum=math.fsum(map(abs, contact)),
                            relative_mismatch=abs(mismatch)/scale if scale else None)
    return result


def drain_row(native, order, matrix_data, outer_V):
    """Recover I_D before the Newton step. RHS1 includes the load mismatch."""
    amp = 1.602192e-19 * NATIVE_CM3 * 1e-4
    resistance = 1e7  # ohm um, pp5 only
    if not math.isclose(matrix_data[-1, -1]*amp, VT/resistance, rel_tol=1e-12):
        raise ValueError("Unexpected pp5 circuit normalization or resistance")
    circuit = native[order.index(-1)]
    inner = finite(circuit["var_before"])*VT
    current = (finite(outer_V)-inner)/resistance - finite(circuit["rhs_before"])*amp
    return inner, current, amp


def compare_drain(native, order, a, n, probe, outer_V, output, metadata):
    # Probe stem denotes the runner configuration, log and adjoint CSV.
    config = json.loads(probe.with_suffix(".json").read_text(encoding="utf-8"))
    if config["contact"] != "drain" or config["simulation_type"] != "terminal_current_adjoint_probe":
        raise ValueError("Expected a drain adjoint probe")
    inner, current, amp = drain_row(native, order, a, outer_V)
    adj = rows(probe.with_suffix(".csv"))
    if (metadata["contact"] != "drain" or not metadata["read_only"] or len(adj) != n or metadata["nodes"] != n
            or any(int(x["node_id"]) != i for i, x in enumerate(adj))
            or not math.isclose(finite(metadata["contact_bias_V"]), inner, abs_tol=1e-15)):
        raise ValueError("Mismatched drain probe")
    derivatives = {}
    with (output / "drain.csv").open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["block", "node", "native", "vela", "delta"])
        for i in order:
            if i < 0:
                continue
            block, node = divmod(i, n)
            k = ("psi", "phin", "phip")[block]
            x = a.get((-1, i), 0.)*amp/(NATIVE_CM3 if block else 1.)
            y = finite(adj[node]["dI_d"+k+"_scaled"])
            label = ("psi", "n", "p")[block]
            if x or y:
                derivatives.setdefault(label, []).append((x, y, node, None))
                w.writerow([label, node, x, y, y-x])
    if len(derivatives) != 3:
        raise ValueError("Incomplete drain derivative support")
    vela = finite(metadata["current_A_per_um"])
    return dict(inner_V=inner, outer_V=outer_V, native_A_per_um=current, vela_A_per_um=vela,
                delta_A_per_um=vela-current, derivatives={k: stats(v) for k, v in derivatives.items()})


def compare(native_stem, system, output, terms=None, drain_probe=None, outer_V=None):
    if (drain_probe is None) != (outer_V is None):
        raise ValueError("Supply both drain probe stem and outer voltage")
    paths = [native_stem.with_suffix(".csv"), native_stem.with_suffix(".mtx"),
             system / "vectors.csv", system / "physical.mtx"]
    native, vela = rows(paths[0]), rows(paths[2])
    n = 2600
    order, errors = map_rows(native, vela, n)
    if len(order) != 6843:
        raise ValueError("Expected pp5 with 6842 device coordinates")
    a = matrix(paths[1], order)
    b = matrix(paths[3], range(3*n))
    defect = linear_defect(native, order, a)
    common = set(order) - {-1}
    if not all((i, i) in a and (i, i) in b for i in common):
        raise ValueError("Missing device diagonal")
    # Classify identity constraints independently of their circuit column.
    def fixed(mat):
        off = {i for i, j in mat if j != i and j >= 0}
        return {i for i in range(n) if i not in off and mat[i, i] == 1}

    constraints = fixed(a)
    if not constraints or constraints != fixed(b):
        raise ValueError("Incompatible potential constraints")
    row_scale = {i: (1.0 if i in constraints else 11.9 / 11.7) if i < n
                 else CARRIER_FACTOR for i in common}
    def block(i):
        return ("psi", "n", "p")[i // n]

    keys = sorted((i, j) for i, j in a.keys() | b.keys() if i in common and j in common)
    if terms or drain_probe:
        if __package__:
            from .capture_density_baseline import verify_probe
        else:
            from capture_density_baseline import verify_probe
        if terms:
            terms_log = verify_probe(system, terms)
            if not terms_log["carrier_term_probe"]["solved_equation_terms"]:
                raise ValueError("Expected solved carrier terms")
        if drain_probe:
            drain_log = verify_probe(system, drain_probe)
    balance = closure(rows(terms), vela, common, n) if terms else None
    if terms:
        paths.append(terms)
    by_block = {}
    output.mkdir(parents=True, exist_ok=False)
    with (output / "entries.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["block", "row_node", "col_node", "native_converted", "vela", "delta"])
        for i, j in keys:
            label = ("constraint" if i in constraints else block(i)) + "/" + block(j)
            x = a.get((i, j), 0.) * row_scale[i] / (1 if j < n else NATIVE_CM3)
            y = b.get((i, j), 0.)
            by_block.setdefault(label, []).append((x, y, i % n, j % n))
            w.writerow([label, i % n, j % n, x, y, y-x])
    rhs = {}
    with (output / "rhs.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["block", "node", "rhs1_converted", "vela", "delta"])
        for i, r in zip(order, native):
            if i < 0:
                continue
            label = "constraint" if i in constraints else block(i)
            x, y = finite(r["rhs_before"]) * row_scale[i], finite(vela[i]["rhs"])
            rhs.setdefault(label, []).append((x, y, i % n, None))
            w.writerow([label, i % n, x, y, y-x])
    result = {"native_linear_defect": defect, "continuity": balance,
              "inputs_sha256": [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths],
              "state_error_V_or_relative": errors, "constraints": len(constraints),
              "device_dofs": len(common), "union": len(keys),
              "native_circuit_entries_excluded": sum(-1 in key for key in a),
              "vela_entries_excluded": sum(i not in common or j not in common for i, j in b),
              "matrix": {k: stats(v) for k, v in by_block.items()},
              "rhs": {k: stats(v) for k, v in rhs.items()}}
    if drain_probe:
        result["drain"] = compare_drain(native, order, a, n, drain_probe, outer_V, output, drain_log)
        result["drain"]["inputs_sha256"] = {
            ext: hashlib.sha256(drain_probe.with_suffix(ext).read_bytes()).hexdigest()
            for ext in (".json", ".log", ".csv")}
    (output / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def stats(records):
    ref = math.fsum(abs(x) for x, *_ in records)
    diff = math.fsum(abs(y-x) for x, y, *_ in records)
    x, y, i, j = max(records, key=lambda r: abs(r[1]-r[0]))
    return dict(count=len(records), native_only=sum(y == 0 and x != 0 for x, y, *_ in records),
                vela_only=sum(x == 0 and y != 0 for x, y, *_ in records),
                native_l1=ref, delta_l1=diff, relative_l1=diff/ref if ref else None,
                max_abs=abs(y-x), row_node=i, col_node=j, native=x, vela=y)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_stem", type=Path)
    parser.add_argument("system", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--terms", type=Path, help="Solved carrier-term CSV for this frozen state")
    parser.add_argument("--drain-probe", type=Path, help="Common stem of drain adjoint JSON, CSV and log")
    parser.add_argument("--outer-V", type=float, help="Applied pp5 load voltage in volts")
    args = parser.parse_args()
    compare(args.native_stem, args.system, args.output, args.terms, args.drain_probe, args.outer_V)
