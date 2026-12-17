"""Independent SG current reconstruction for contact-adjacent, unprojected Si triangles.

Inputs use micrometres, normalized potential, cm^-3, cm^2/(V s) and
dimensionless conduction offsets. The CSV probe records particle flux.
"""
import argparse
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path


def decimal(x):
    return Decimal.from_float(float(x))


def edge(vt, x0, x1, n0, n1):
    """Return the electron drop from two Bernoulli products and log imbalance."""
    eta = x1 - x0
    weight = eta / (eta.exp() - 1) if eta else Decimal(1)
    drop = vt * weight * (n1 - n0 * eta.exp())
    return drop, eta + (n0 / n1).ln()


def reconstruct(points, drops, mu):
    (x, y), (u, v), (s, t) = points
    a, b, c, d = u - x, v - y, s - x, t - y
    det = a*d - b*c
    if not det:
        raise ValueError("degenerate triangle")
    h, k = drops
    return (h*d - k*b)*mu/det, (a*k - c*h)*mu/det


def audit(folder, offsets, cells):
    import h5py
    mesh = json.loads((folder / "mesh.json").read_text())
    with offsets.open() as f:
        bands = [decimal(row[0]) for row in csv.reader(f)]
    if len(bands) != len(mesh["nodes"]):
        raise ValueError("offset count differs from mesh size")
    with (folder / "source.csv").open() as f:
        rows = {int(r["cell_id"]): r for r in csv.DictReader(f)
                if r["carrier"] == "electron" and int(r["cell_id"]) in cells}
    with h5py.File(folder / "stage03_state.h5") as h, localcontext() as context:
        context.prec = 80
        fields = h["fields"]
        meta = json.loads(h.attrs["metadata_json"])
        vt = decimal(meta["population_potential_scale_V"])
        if (meta["population_concentration_m3_per_internal"] != 1e6
                or vt != decimal(1.380662e-23 * 300 / 1.602192e-19)
                or meta["normalized_population_low_schema"] != "vela.normalized-population-low.v1"):
            raise ValueError("expected U-2022 300 K two-part TCAD coordinates")
        for cid in cells:
            r = rows[cid]
            if r["contact_adjacent"] != "1":
                raise ValueError("partial-layer projection is outside this audit")
            vertex = int(dict(v.split("=", 1) for v in r["branch_details"].split(";"))["source_vertex"])
            tri = mesh["triangles"][cid]["node_ids"]
            a = tri.index(vertex)
            ids = tri[a:] + tri[:a]
            points = [[decimal(mesh["nodes"][i][k]) / 10000 for k in "xy"] for i in ids]
            def pair(i, high, low):
                return decimal(fields[high][i]) + decimal(fields[low][i])
            x = [pair(i, "population_psi_normalized", "population_psi_low_normalized") + bands[i]
                 for i in ids]
            n = [pair(i, "population_electrons_internal", "population_electrons_low_internal")
                 for i in ids]
            mu = decimal(r["final_mobility"])
            q = decimal(1.602192e-19)
            measured = [decimal(r["current_" + k]) * q for k in "xy"]
            for i in range(3):
                order = [i, (i+1) % 3, (i+2) % 3]
                drops, imbalance = zip(*(edge(vt, x[i], x[j], n[i], n[j]) for j in order[1:]))
                jx, jy = reconstruct([points[j] for j in order], drops, mu * q)
                norm = (jx*jx + jy*jy).sqrt()
                err = ((jx-measured[0])**2 + (jy-measured[1])**2).sqrt()
                yield [cid, *[ids[j] for j in order], int(i == 0),
                       *map(float, (*imbalance, jx, jy, norm, err))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("offsets", type=Path, help="headerless conduction,narrowing CSV in node order")
    parser.add_argument("cells", type=int, nargs="+")
    args = parser.parse_args()
    import sys
    writer = csv.writer(sys.stdout)
    writer.writerow("cell anchor end1 end2 selected imbalance1 imbalance2 Jx_A_cm2 Jy_A_cm2 norm_A_cm2 delta_A_cm2".split())
    writer.writerows(audit(args.folder, args.offsets, args.cells))


if __name__ == "__main__":
    main()
