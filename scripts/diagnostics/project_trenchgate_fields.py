"""Project TrenchGate element diagnostics to silicon vertices without changing the solve.

Use a single mesh and a common physical state. All IDs in the CSV are Vela
indices. Inputs come from the SG, element-box and PhuMob source probes.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


# Match the sentaurus_u2022_12 profile of the input decks.
CHARGE = 1.602192e-19


def columns(path, fields):
    with path.open() as f:
        header = next(csv.reader(f))
    values = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2,
                        usecols=[header.index(key) for key in fields])
    if not len(values) or not np.isfinite(values).all():
        raise ValueError(f"invalid data in {path}")
    return values.T


def indices(values, size):
    if (values < 0).any() or (values >= size).any() or (values != np.floor(values)).any():
        raise ValueError("unexpected index")
    return values.astype(int)


def cell_current(tri, coords, a, b, flux, mobility, mu):
    # Use the best-conditioned pair of active edges. Define the projected
    # current in the orientation of each directed edge before solving in 2-D.
    lookup = {(i, j): (k, 1) for k, (i, j) in enumerate(zip(a, b))}
    lookup.update({(j, i): (k, -1) for (i, j), (k, _) in lookup.copy().items()})
    nxt = np.roll(tri, -1, axis=1)
    direction = coords[nxt]-coords[tri]
    direction /= np.linalg.norm(direction, axis=2)[:, :, None]
    prev = np.roll(direction, 1, axis=1)
    det = direction[:, :, 0]*prev[:, :, 1]-direction[:, :, 1]*prev[:, :, 0]
    active = np.array([mobility[lookup[i, j][0]] > 0 for i, j in zip(tri.ravel(), nxt.ravel())])
    active = active.reshape(tri.shape)
    valid = active & np.roll(active, 1, axis=1)
    if not valid.any(axis=1).all():
        raise ValueError("no independent pair of active SG edges")
    best = np.argmax(abs(det)*valid, axis=1)
    row = np.arange(len(tri))
    if (abs(det[row, best]) < 1e-14).any():
        raise ValueError("degenerate silicon cell")

    def projection(slot):
        i, j = tri[row, slot], nxt[row, slot]
        edge, sign = np.array([lookup[p, q] for p, q in zip(i, j)]).T
        if (mobility[edge] <= 0).any():
            raise ValueError("missing SG mobility on a selected edge")
        return flux[edge]*sign*mu/mobility[edge]

    u, v = projection(best), projection((best-1)%3)
    p, q = direction[row, best], prev[row, best]
    return ((q[:, 1]*u-p[:, 1]*v)/det[row, best],
            (p[:, 0]*v-q[:, 0]*u)/det[row, best])


def project(mesh, edges=None, boxes=None, avalanche=None, local=None):
    region, = [r for r in mesh["regions"] if r["name"] == "Silicon_1" and r["material"] == "Si"]
    tri = np.asarray([c["node_ids"] for c in mesh["triangles"]])
    si = tri[region["cell_ids"]]
    ids = np.unique(si)
    xy = np.array([(p["x"], p["y"]) for p in mesh["nodes"]])
    m = len(xy)
    result = dict(projected_id=ids, x_um=xy[ids, 0], y_um=xy[ids, 1])
    if edges:
        fields = ["node0", "node1", "couple_m"]
        for carrier in ("electron", "hole"):
            fields.extend([carrier+"_particle_flux_density_per_couple_m2_s", carrier+"_mobility_m2_V_s"])
        a, b, dual, en, mn, hp, mp = columns(edges, fields)
        a, b = indices(a, m), indices(b, m)
        use = np.isin(a, ids) & np.isin(b, ids)
        i, j = a[use], b[use]
        expected = np.unique(np.sort(np.vstack((si[:, [0, 1]], si[:, [1, 2]], si[:, [2, 0]])), axis=1), axis=0)
        pairs = np.sort(np.column_stack((i, j)), axis=1)
        if len(pairs) != len(expected) or not np.array_equal(np.unique(pairs, axis=0), expected):
            raise ValueError("expected each silicon edge exactly once")
        dx, dy = (xy[j]-xy[i]).T
        length = np.hypot(dx, dy)
        if (length <= 0).any():
            raise ValueError("zero length edge")
        dx, dy = dx/length, dy/length

        def scatter(value):
            return (np.bincount(i, value, minlength=m)+np.bincount(j, value, minlength=m))[ids]

        for key, sign, flux, mobility in [("e", -1, en, mn), ("h", 1, hp, mp)]:
            # SG particle flux per area includes the unit-coupling diagnostic on zero dual faces.
            z = sign*CHARGE*flux[use]/1e4
            weight = (mobility[use] > 0).astype(float)
            xx, xy0, yy, xz, yz = [scatter(weight*v) for v in (dx*dx, dx*dy, dy*dy, dx*z, dy*z)]
            det = xx*yy-xy0*xy0
            if (det <= 0).any():
                raise ValueError("singular silicon edge stencil")
            result[key+"_Jx_A_cm2"] = (yy*xz-xy0*yz)/det
            result[key+"_Jy_A_cm2"] = (xx*yz-xy0*xz)/det
            w = weight*dual[use]/length
            if (scatter(w) <= 0).any():
                raise ValueError("invalid box weights")
            result[key+"_edge_mu_cm2_Vs"] = scatter(w*mobility[use]*1e4)/scatter(w)

    def vertices(cell, node):
        c, i = indices(cell, len(tri)), indices(node, m)
        mask = np.isin(c, region["cell_ids"])
        actual = np.sort(c[mask]*m+i[mask])
        expected = np.sort((np.array(region["cell_ids"])[:, None]*m+si).ravel())
        if not np.array_equal(actual, expected):
            raise ValueError("expected each silicon cell vertex exactly once")
        return mask, i[mask]

    if boxes:
        c, nodes, measure, cn, cp = columns(boxes, ["cell_id", "node_id", "measure_m2", "electron_mobility_m2_V_s",
                                           "hole_mobility_m2_V_s"])
        mask, index = vertices(c, nodes)
        # Order by cell ID. Each cell probe repeats a single scalar on its three vertices.
        cell = c[mask].astype(int)
        # Vertex mobility in the TrenchGate plots uses inverse geometric
        # triangle area. The control volume measure below is for integration.
        left, right = (xy[si[:, k]] - xy[si[:, 0]] for k in (1, 2))
        twice_area = np.abs(left[:, 0]*right[:, 1] - left[:, 1]*right[:, 0])
        if not np.isfinite(twice_area).all() or (twice_area <= 0).any():
            raise ValueError("invalid silicon triangle area")
        weight = np.zeros(len(tri))
        weight[region["cell_ids"]] = twice_area.min() / twice_area
        inverse = weight[cell]
        inverse_sum = np.bincount(index, inverse)[ids]
        area = measure[mask]
        den = np.bincount(index, area)[ids]
        if (den <= 0).any() or (area < 0).any():
            raise ValueError("invalid vertex area")
        for key, mu, sign, raw, edge_mu in [
                ("e", cn, -1, en if edges else None, mn if edges else None),
                ("h", cp, 1, hp if edges else None, mp if edges else None)]:
            values = np.zeros(len(tri))
            values[cell] = mu[mask]
            np.testing.assert_array_equal(values[cell], mu[mask])
            if edges:
                jx, jy = cell_current(si, xy, a, b, raw*sign*CHARGE/1e4, edge_mu,
                                      values[region["cell_ids"]])
                for axis, field in [("x", jx), ("y", jy)]:
                    by_cell = np.zeros(len(tri))
                    by_cell[region["cell_ids"]] = field
                    result[key+"_cell_J"+axis+"_A_cm2"] = np.bincount(index, area*by_cell[cell])[ids]/den
            result[key+"_inverse_area_mu_cm2_Vs"] = (
                np.bincount(index, inverse*mu[mask]*1e4)[ids] / inverse_sum)
            result[key+"_box_mu_cm2_Vs"] = np.bincount(index, area*mu[mask]*1e4)[ids]/den
            result[key+"_cell_mu_cm2_Vs"] = (np.bincount(index, mu[mask]*1e4)[ids] /
                                             np.bincount(index)[ids])
    if local:
        c, nodes, measure, vn, vp = columns(local, ["cell_id", "node_id", "measure_m2",
                                                 "electron_mobility_m2_V_s", "hole_mobility_m2_V_s"])
        mask, index = vertices(c, nodes)
        area = measure[mask]
        den = np.bincount(index, area)[ids]
        if (den <= 0).any() or (area < 0).any():
            raise ValueError("invalid vertex area")
        for key, mu in [("e", vn), ("h", vp)]:
            result[key+"_vertex_mu_cm2_Vs"] = np.bincount(index, area*mu[mask]*1e4)[ids]/den
    if avalanche:
        # The area belongs to the vertex. Count it once per carrier, not twice
        # in the denominator of the pair generation rate.
        with avalanche.open() as stream:
            rows = list(csv.DictReader(stream))
        if {r["carrier"] for r in rows} != {"electron", "hole"}:
            raise ValueError("expected both carriers")
        weights = []
        for key, carrier in [("e", "electron"), ("h", "hole")]:
            c, nodes, volume, source = np.array([
                [float(r[k]) for k in ("cell_id", "node_id", "source_measure", "source_integral")]
                for r in rows if r["carrier"] == carrier]).T
            mask, index = vertices(c, nodes)
            den = np.bincount(index, volume[mask])[ids]
            if (den <= 0).any():
                raise ValueError("missing source support")
            weights.append(den)
            result[key+"_generation_cm3_s"] = np.bincount(index, source[mask])[ids]/den
        np.testing.assert_allclose(*weights, rtol=1e-12, atol=0)
        result["pair_generation_cm3_s"] = result["e_generation_cm3_s"]+result["h_generation_cm3_s"]
    if not np.isfinite(np.column_stack(list(result.values()))).all():
        raise ValueError("nonfinite projected fields")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mesh", type=Path)
    ap.add_argument("output", type=Path)
    for option in ("edges", "boxes", "avalanche", "local"):
        ap.add_argument("--"+option, type=Path)
    args = ap.parse_args()
    if not (args.edges or args.boxes or args.avalanche or args.local):
        ap.error("at least one probe required")
    result = project(json.loads(args.mesh.read_text()), args.edges, args.boxes, args.avalanche, args.local)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(result)
        writer.writerows(zip(*result.values()))
