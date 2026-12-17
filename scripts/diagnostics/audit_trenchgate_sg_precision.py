"""Check maximum-angle SG support and full-step binary64 traces for TrenchGate.

geometry takes the original and Al-projected Vela mesh JSON plus raw XY columns
in the original (unprojected) TDR vertex order, written with 17 significant
digits. Only input coordinates are used to select vertices. An optional output
TDR coordinate file checks the unit conversion independently.
trace consumes slot,before,low,dx,alpha,candidate,after,tail CSV snapshots.
It checks unprotected updates with exact rational arithmetic.
"""
import argparse
import csv
from fractions import Fraction
import json
import math
from pathlib import Path


def read_xy(path):
    coords = []
    for line in path.read_text().splitlines():
        x, y = map(float, line.split())
        if not math.isfinite(x) or not math.isfinite(y):
            raise ValueError("nonfinite coordinate")
        coords.append((x, y))
    if not coords:
        raise ValueError("no coordinates")
    return coords


def support(points, length):
    """Return local vertex and all three scores in the solver's operation order."""
    if len(points) != 3 or not math.isfinite(length) or length <= 0:
        raise ValueError("expected Tri3 and positive reference length")
    p = [(x / length, y / length) for x, y in points]
    directions = []
    for (x, y), (u, v) in zip(p, p[1:] + p[:1]):
        dx, dy = u - x, v - y
        size = math.sqrt(dx * dx + dy * dy)
        if not math.isfinite(size) or size == 0:
            raise ValueError("invalid normalized edge length")
        inv = 1.0 / size
        directions.append((dx * inv, dy * inv))
    scores = [abs(u * y - v * x) for (u, v), (x, y) in
              zip(directions[-1:] + directions[:-1], directions)]
    if not math.isfinite(max(scores)) or max(scores) == 0:
        raise ValueError("degenerate triangle")
    return scores.index(max(scores)), scores


def project(original, projected, coords):
    # The existing Al projection retains the increasing order of original IDs.
    nodes = original["nodes"]
    if len(coords) != len(nodes) or any(n["id"] != i for i, n in enumerate(nodes)):
        raise ValueError("input vertex count or order mismatch")
    materials = {r["id"]: r["material"] for r in original["regions"]}
    kept = sorted({i for c in original["triangles"] if materials[c["region_id"]] != "Aluminum"
                   for i in c["node_ids"]})
    if len(kept) != len(projected["nodes"]):
        raise ValueError("unexpected Al projection size")
    result = []
    for index, source in enumerate(kept):
        dest = projected["nodes"][index]
        if dest["id"] != index or source < 0 or source >= len(nodes):
            raise ValueError("invalid projected node order")
        point = tuple(a * 1e4 for a in coords[source])
        for key, value in zip(("x", "y"), point):
            if nodes[source][key] != dest[key]:
                raise ValueError("projected node identity mismatch")
            # Permit only differences comparable to the GRD decimal rounding.
            if not abs(value - dest[key]) <= 8 * math.ulp(value):
                raise ValueError(f"TDR and GRD geometry differ at vertex {source}")
        result.append(point)
    return result


def geometry(args):
    full = json.loads(args.original.read_text())
    mesh = json.loads(args.projected.read_text())
    raw = read_xy(args.input_cm)
    exact = project(full, mesh, raw)
    if args.check_um:
        if [(x * 1e4, y * 1e4) for x, y in raw] != read_xy(args.check_um):
            raise ValueError("input and output TDR coordinates disagree")
    text = [(n["x"], n["y"]) for n in mesh["nodes"]]
    cells = next(r["cell_ids"] for r in mesh["regions"] if r["name"] == args.region)
    records = []
    for cid in cells:
        tri = mesh["triangles"][cid]
        ids = tri["node_ids"]
        if tri["id"] != cid or any(i < 0 or i >= len(text) for i in ids):
            raise ValueError("invalid connectivity")
        old, before = support([text[i] for i in ids], args.length_um)
        new, after = support([exact[i] for i in ids], args.length_um)
        if old != new:
            records.append([cid, ids[old], ids[new], *ids, *before, *after])
    if not cells:
        raise ValueError("empty region")
    args.output.mkdir(parents=True, exist_ok=False)
    with (args.output / "projected.xy").open("w") as f:
        for x, y in exact:
            f.write(f"{x:.17g} {y:.17g}\n")
    with (args.output / "vertices.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("cell old new i j k old_i old_j old_k new_i new_j new_k".split())
        writer.writerows(records)
    count = sum(x != a for t, u in zip(text, exact) for x, a in zip(t, u))
    print(json.dumps(dict(vertices=len(text), coordinates_changed=count,
                          cells=len(cells), changed=len(records))))


def trace_stats(rows):
    count = skipped = lost = retained = 0
    max_before = max_after = 0.0
    for i, row in enumerate(rows):
        if int(row["slot"]) != i:
            raise ValueError("trace slot mismatch")
        x, low, dx, alpha, candidate, hi, tail = (
            float(row[k]) for k in ("before", "low", "dx", "alpha", "candidate", "after", "tail"))
        if not all(map(math.isfinite, (x, low, dx, alpha, candidate, hi, tail))) or alpha != 1.0:
            raise ValueError("requires finite full steps")
        if x + dx != candidate:
            skipped += 1
            continue
        target = Fraction(x) + Fraction(low) + Fraction(dx)
        scale = Fraction(math.ulp(hi))
        before = float(abs(target - Fraction(candidate)) / scale)
        after = float(abs(target - Fraction(hi) - Fraction(tail)) / scale)
        count += 1
        lost += int(before > 0)
        retained += int(after < before)
        max_before = max(max_before, before)
        max_after = max(max_after, after)
    if not count:
        raise ValueError("no simple updates")
    return dict(simple=count, other=skipped, rounded=lost, improved=retained,
                max_candidate_error_ulp=max_before, max_pair_error_ulp=max_after)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    geo = commands.add_parser("geometry")
    for name in ("original", "projected", "input_cm", "output"):
        geo.add_argument(name, type=Path)
    geo.add_argument("--check-um", type=Path)
    geo.add_argument("--region", default="Silicon_1")
    geo.add_argument("--length-um", type=float, required=True)
    trace = commands.add_parser("trace")
    trace.add_argument("snapshots", type=Path, nargs="+")
    args = parser.parse_args()
    if args.command == "geometry":
        geometry(args)
    else:
        for path in args.snapshots:
            with path.open(newline="") as stream:
                print(json.dumps(dict(snapshot=str(path), **trace_stats(csv.DictReader(stream)))))


if __name__ == "__main__":
    main()
