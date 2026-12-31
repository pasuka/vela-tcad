"""Audit a frozen density system without changing its accepted solution."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

if __package__:
    from .capture_density_baseline import capture, read, verify_probe
else:
    from capture_density_baseline import capture, read, verify_probe


def table(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def probe(runner, folder, config, kind, tag, **options):
    cfg = dict(config, simulation_type=kind, output_csv=tag+".csv", **options)
    (folder / (tag+".json")).write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    with (folder / (tag+".log")).open("w") as log:
        subprocess.run([runner.resolve(), "--config", tag+".json"], cwd=folder,
                       stdout=log, stderr=subprocess.STDOUT, check=True)


def check_edges(edges, terms, flux_to_amp):
    """Reassemble signed and absolute continuity flux rows before constraints."""
    if not math.isfinite(flux_to_amp) or flux_to_amp <= 0:
        raise ValueError("Invalid continuity current scale")
    n = len(terms)
    carriers = ("electron", "hole")
    rows = {(k, i): [] for k in carriers for i in range(n)}
    cells = {}
    mesh_edges = set()
    for e in edges:
        i, j = int(e["node0"]), int(e["node1"])
        cell = int(e["cell"]) if e["cell"] != "" else None
        key, flux = e["carrier"], float(e["flux"])
        if not ((cell is None or cell >= 0) and 0 <= i < n and 0 <= j < n and i != j and key in carriers
                and math.isfinite(flux) and math.isfinite(float(e["flux_A_per_um"]))):
            raise ValueError("Invalid oriented edge")
        if not math.isclose(float(e["flux_A_per_um"]), flux * flux_to_amp,
                            rel_tol=8 * math.ulp(1.), abs_tol=0.):
            raise ValueError("Oriented flux has inconsistent A/um value")
        if cell is None:
            edge = min(i, j), max(i, j), key
            if edge in mesh_edges:
                raise ValueError("Duplicate mesh edge")
            mesh_edges.add(edge)
        else:
            pair = cells.setdefault(cell, {k: set() for k in carriers})[key]
            if (i, j) in pair:
                raise ValueError("Duplicate oriented edge")
            pair.add((i, j))
        rows[key, i].append(flux)
        rows[key, j].append(-flux)
    if bool(cells) == bool(mesh_edges):
        raise ValueError("Expected either per-cell or mesh-edge transport samples")
    if any((i, j, k) not in mesh_edges for i, j, _ in mesh_edges for k in carriers):
        raise ValueError("Missing mesh-edge carrier")
    for cell in cells.values():
        pairs = cell["electron"]
        if (pairs != cell["hole"] or len(pairs) != 3
                or len({i for i, _ in pairs}) != 3 or {i for i, _ in pairs} != {j for _, j in pairs}):
            raise ValueError("Incomplete Tri3 cycle")
    worst = 0.
    for i, t in enumerate(terms):
        if int(t["node_id"]) != i:
            raise ValueError("Unordered carrier terms")
        for k in carriers:
            contributions = rows[k, i]
            signed = float(t[k+"_flux"])
            scale = float(t[k+"_flux_abs_sum"])
            # Legacy Dirichlet rows replace transport with a contact constraint.
            if mesh_edges and int(t[k+"_continuity_active"]) == 0:
                if signed != 0 or scale != 0:
                    raise ValueError("Unexpected prescribed carrier row")
                continue
            err = max(abs(signed-math.fsum(contributions)), abs(scale-math.fsum(map(abs, contributions))))
            if not (math.isfinite(scale) and math.isfinite(signed) and err <= 64*math.ulp(1.)*scale):
                raise ValueError(f"Edge reconstruction failed on {k} node {i}: {err} / {scale}")
            if scale:
                worst = max(worst, err/scale)
    return dict(cells=len(cells), mesh_edges=len(mesh_edges)//2, contributions=len(edges), max_error_over_abs_sum=worst)


def edge_map(edges):
    """Combine both cells of an interior edge, oriented toward increasing node ID."""
    grouped = {}
    cells = {}
    modes = set()
    for row in edges:
        i, j = int(row["node0"]), int(row["node1"])
        carrier, value = row["carrier"], float(row["flux_A_per_um"])
        if not (i >= 0 and j >= 0 and i != j and carrier in ("electron", "hole") and math.isfinite(value)):
            raise ValueError("Invalid current contribution")
        key = min(i, j), max(i, j), carrier
        cell = row.get("cell", "")
        cell = int(cell) if cell != "" else None
        modes.add(cell is None)
        ids = cells.setdefault(key, set())
        if len(modes) > 1 or (cell is not None and cell < 0) or cell in ids:
            raise ValueError("Invalid or duplicate cell/edge contribution")
        ids.add(cell)
        grouped.setdefault(key, []).append(value if i < j else -value)
    for (i, j, _), ids in cells.items():
        if any(cells.get((i, j, k)) != ids for k in ("electron", "hole")):
            raise ValueError("Incomplete carrier support")
    if not grouped or any(len(v) > 2 for v in grouped.values()):
        raise ValueError("Expected one or two cell contributions per edge and carrier")
    return {key: math.fsum(parts) for key, parts in grouped.items()}


def compare_edges(reference, candidate, output):
    ref, actual = edge_map(reference), edge_map(candidate)
    if ref.keys() != actual.keys():
        raise ValueError("Different edge or carrier support")
    errors = []
    with output.open("x", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["node0", "node1", "carrier", "reference_A_per_um", "vela_A_per_um", "delta_A_per_um"])
        for key in sorted(ref):
            delta = actual[key] - ref[key]
            w.writerow([*key, ref[key], actual[key], delta])
            errors.append(abs(delta))
    return dict(count=len(errors), max_abs_A_per_um=max(errors), l1_A_per_um=math.fsum(errors))


def sample_edges(runner, folder, cfg):
    probe(runner, folder, cfg, "newton_carrier_term_probe", "terms",
          carrier_term_probe={"solved_equation_terms": True}, density_flux_output_csv="edges.csv")
    metadata = verify_probe(folder / "system", folder / "terms", folder / "edges.csv")
    scale = metadata["flux_to_A_per_um"]
    return dict(check_edges(table(folder / "edges.csv"), table(folder / "terms.csv"), scale),
                flux_to_A_per_um=scale)


def check_port(edges, adjoint, contact, current):
    """Compare the oriented cut in physical units with the independent terminal operator."""
    nodes = {int(row["node_id"]) for row in adjoint if contact in row["contacts"].split(";")}
    parts = []
    for row in edges:
        side = (int(row["node0"]) in nodes) - (int(row["node1"]) in nodes)
        if side:
            sign = 1 if row["carrier"] == "hole" else -1
            parts.append(side * sign * float(row["flux_A_per_um"]))
    total = math.fsum(parts)
    if not parts or not abs(total - current) <= 64 * math.ulp(1.) * math.fsum(map(abs, parts)):
        raise ValueError(f"Edge current disagrees with terminal operator at {contact}")
    return total


def primal_step(system):
    """Solve J dx = -F independently of the runner's transpose solve, once per state."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    rhs = np.array([float(row["rhs"]) for row in table(system / "vectors.csv")])
    with (system / "physical.mtx").open() as stream:
        next(stream)
        n, m, nnz = map(int, next(stream).split())
        entries = [(int(i)-1, int(j)-1, float(x)) for i, j, x in map(str.split, stream)]
    if not n or n != m or n != len(rhs) or len(entries) != nnz:
        raise ValueError("Unexpected frozen system dimensions")
    rows, cols, values = zip(*entries)
    matrix = coo_matrix((values, (rows, cols)), shape=(n, n)).tocsc()
    # Scale both axes to retain minority carrier columns at very low density.
    def scales(a, axis):
        peak = abs(a).max(axis=axis).toarray().ravel()
        if not np.all(np.isfinite(peak) & (peak > 0)):
            raise ValueError("Invalid primal scaling")
        return peak

    row = scales(matrix, 1)
    scaled = matrix.multiply((1 / row)[:, None]).tocsc()
    col = scales(scaled, 0)
    step = splu(scaled.multiply(1 / col).tocsc()).solve(rhs / row) / col
    # Componentwise backward error in the original, unequilibrated equations.
    residual = abs(matrix @ step - rhs)
    scale = abs(matrix) @ abs(step) + abs(rhs)
    if not np.isfinite(step).all() or not np.isfinite(scale).all():
        raise ValueError("Nonfinite primal response")
    error = float(np.max(np.divide(residual, scale, out=residual.copy(), where=scale != 0)))
    if not error < 1e-8:
        raise ValueError(f"Inconsistent frozen primal step: {error}")
    return step, error


def port_response(raw, current, delta, gradient, step):
    """Report sensitivity of the sign without interpreting it as convergence."""
    estimate = math.fsum([current, *delta.values()])
    if not all(math.isfinite(x) for x in (raw, current, estimate)):
        raise ValueError("Nonfinite terminal current")

    def sign(x):
        return (x > 0) - (x < 0)

    result = dict(raw_A_per_um=raw, operator_A_per_um=current, correction_A_per_um=delta,
                  first_order_A_per_um=estimate, raw_sign=sign(raw), first_order_sign=sign(estimate),
                  sign_changed=sign(raw) != sign(estimate),
                  operator_minus_raw_A_per_um=current-raw, first_order_minus_raw_A_per_um=estimate-raw)
    if step is not None:
        terms = [g * float(dx) for g, dx in zip(gradient, step, strict=True)]
        primal = math.fsum([current, *terms])
        scale = max(abs(primal), abs(estimate))
        gap = abs(primal - estimate) / scale if scale else 0.
        if not math.isfinite(primal) or not gap < 1e-8:
            raise ValueError(f"Primal and adjoint terminal estimates disagree: {gap}")
        result.update(primal_A_per_um=primal, primal_adjoint_relative_gap=gap)
    return result


def correction(system, adjoint, n):
    if len(adjoint) != n or any(int(a["node_id"]) != i for i, a in enumerate(adjoint)):
        raise ValueError("Unexpected adjoint ordering")
    blocks = ("poisson", "electron", "hole")
    lam = [float(a["lambda_"+k]) for k in blocks for a in adjoint]
    # Historical column names. In density mode the scaled entries are
    # derivatives with respect to the three packed blocks psi, n, p.
    g = [float(a["dI_d"+k+"_scaled"]) for k in ("psi", "phin", "phip") for a in adjoint]
    columns = [[] for _ in g]
    with (system / "physical.mtx").open() as stream:
        next(stream)
        next(stream)
        for line in stream:
            i, j, v = line.split()
            columns[int(j)-1].append(float(v)*lam[int(i)-1])
    # Check against the actual exported operator before using its RHS.
    norm = math.hypot(*g)
    if not (math.isfinite(norm) and norm > 0):
        raise ValueError("Expected a conducting contact")
    rel = math.hypot(*(math.fsum(col)-v for col, v in zip(columns, g)))/norm
    if not rel < 1e-8:
        raise ValueError(f"Inconsistent frozen adjoint: {rel}")
    rhs = table(system / "vectors.csv")
    blocks_delta = {k: math.fsum(lam[i]*float(rhs[i]["rhs"]) for i in range(b*n, (b+1)*n))
                    for b, k in enumerate(blocks)}
    return rel, blocks_delta, g


def audit(runner, deck, folder, contacts, edge_reference=None, *, verify_primal=False):
    cfg = read(deck)
    solver = cfg["solver"]
    if (solver.get("primary_variable_coordinates") != "unit" or solver.get("compensated_population_state")
            or cfg["sweep"].get("external_circuit")):
        raise ValueError("Requires ordinary unit density coordinates and voltage drive")
    if not contacts or len(set(contacts)) != len(contacts):
        raise ValueError("Specify distinct conducting contacts")
    baseline = capture(runner, deck, folder)
    frozen = read(folder / "probe.json")
    result = {"edges": sample_edges(runner, folder, frozen), "contacts": {},
              "convergence": baseline["convergence"], "first_order_is_diagnostic": True}
    if edge_reference:
        result["edge_comparison"] = compare_edges(
            table(edge_reference), table(folder / "edges.csv"), folder / "edges_delta.csv")
    step = None
    if verify_primal:
        step, result["primal_componentwise_backward_error"] = primal_step(folder / "system")
    edges = table(folder / "edges.csv")
    for i, name in enumerate(contacts):
        raw = baseline["terminal_A_per_um"][name]
        tag = f"port{i}"
        probe(runner, folder, frozen, "terminal_current_adjoint_probe", tag, contact=name)
        data = verify_probe(folder / "system", folder / tag)
        if not data["read_only"] or data["nodes"] != baseline["nodes"] or data["contact"] != name:
            raise ValueError("Unexpected terminal probe")
        adjoint = table(folder / (tag+".csv"))
        rel, delta, gradient = correction(folder / "system", adjoint, data["nodes"])
        current = data["current_A_per_um"]
        cut = check_port(edges, adjoint, name, current)
        port = port_response(raw, current, delta, gradient, step)
        port.update(edge_cut_A_per_um=cut, adjoint_relative_defect=rel)
        result["contacts"][name] = port
    result["selected_contact_sums_A_per_um"] = {
        k: math.fsum(r[k + "_A_per_um"] for r in result["contacts"].values())
        for k in ("raw", "operator", "first_order")}
    (folder / "audit.json").write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("runner", "deck", "output"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--contact", action="append", required=True)
    parser.add_argument("--edge-reference", type=Path, help="Oriented reference flux CSV, same mesh and state")
    parser.add_argument("--verify-primal", action="store_true",
                        help="Cross-check the adjoint estimate with a SciPy SuperLU solve")
    args = parser.parse_args()
    print(json.dumps(audit(args.runner, args.deck, args.output, args.contact, args.edge_reference,
                           verify_primal=args.verify_primal)))
