"""Diagnose TrenchGateNMOS silicon currents from an accepted VTU and element_box_probe.

The input uses micrometres, cm^-3, volts and the 300 K sentaurus_u2022_12
constants. The probe must be generated from the same final state and mesh.
No reference currents enter the reconstruction. Do not use the rounded VTU
state for a continuity residual or as a substitute for Newton input.
"""
import argparse
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from vela_sdevice.vtu import read_numeric_array


Q = 1.602192e-19
VT = 1.380662e-23 * 300 / Q


def bernoulli(x):
    # Use B(x) = x exp(-x) / (1-exp(-x)) for large positive x.
    large = x > 50
    result = np.ones_like(x)
    small = ~large & (x != 0)
    result[small] = x[small] / np.expm1(x[small])
    result[large] = x[large] * np.exp(-x[large]) / -np.expm1(-x[large])
    return result


def edge_currents(density, qf, mobility, lengths, electron):
    """Oriented 0->1, 1->2, 2->0 conventional current density in A/cm²."""
    if np.any(density <= 0) or np.any(mobility <= 0) or np.any(lengths <= 0):
        raise ValueError("expected positive concentrations, mobility and lengths")
    sign = 1 if electron else -1
    other = np.roll(density, -1, axis=1)
    drive = sign * (np.roll(qf, -1, axis=1) - qf) / VT
    eta = np.log(other) - np.log(density) + drive
    drop = np.where(drive > 0,
                    density * bernoulli(-eta) * np.expm1(-np.maximum(drive, 0)),
                    -other * bernoulli(eta) * np.expm1(np.minimum(drive, 0)))
    return sign * Q * VT * mobility[:, None] * drop / (lengths * 1e-4)


def reconstruct(tangent, current, area, coefficient, edge_cutoff):
    """Return three diagnostic choices and the one-active-edge mask."""
    prev = np.roll(tangent, 1, axis=1)
    det = tangent[:, :, 0] * prev[:, :, 1] - tangent[:, :, 1] * prev[:, :, 0]
    if (np.abs(det) < 1e-14).any() or (area < 0).any():
        raise ValueError("degenerate triangle or negative control area")
    row = np.arange(len(current))
    by_angle = np.abs(det).argmax(axis=1)
    by_area = area.argmax(axis=1)
    before = np.roll(current, 1, axis=1)
    pairs = np.stack((prev[:, :, 1]*current - tangent[:, :, 1]*before,
                      tangent[:, :, 0]*before - prev[:, :, 0]*current), axis=2) / det[:, :, None]
    active = coefficient > edge_cutoff
    count = active.sum(axis=1)
    if (count == 0).any():
        raise ValueError("edge cutoff removes all edges of a triangle")
    edge = active.argmax(axis=1)
    single = count == 1
    box = pairs[row, by_area]
    along = tangent[row, edge] * current[row, edge, None]
    return {"angle": pairs[row, by_angle], "box": box,
            "box_tangent": np.where(single[:, None], along, box)}, single


def run(args):
    mesh = json.loads(args.mesh.read_text(encoding="utf-8"))
    xy = np.array([(v["x"], v["y"]) for v in mesh["nodes"]])
    region = next(r for r in mesh["regions"] if r["name"] == args.region)
    if region["material"] != "Si":
        raise ValueError("expected silicon")
    cells = np.asarray(region["cell_ids"])
    tri = np.asarray([mesh["triangles"][i]["node_ids"] for i in cells])
    ids = np.unique(tri)
    probe = np.loadtxt(args.box, delimiter=",", skiprows=1, ndmin=2)
    if probe.shape != (3 * len(mesh["triangles"]), 7):
        raise ValueError("expected element_box_probe table for all triangles")
    probe = probe.reshape(-1, 3, 7)[cells]
    np.testing.assert_array_equal(probe[:, :, 0], np.broadcast_to(cells[:, None], tri.shape))
    np.testing.assert_array_equal(probe[:, :, 1], np.broadcast_to(np.arange(3), tri.shape))
    np.testing.assert_array_equal(probe[:, :, 2], tri)
    vt = ET.parse(args.vtu).getroot()
    points = np.asarray(read_numeric_array(vt.find(".//Points/DataArray"), vt)).reshape(-1, 3)
    np.testing.assert_allclose(points[:, :2], xy, rtol=0, atol=1e-12)
    data = {v.get("Name"): v for v in vt.findall(".//PointData/DataArray")}

    def get(name):
        return np.asarray(read_numeric_array(data[name], vt)).reshape(len(xy))[tri]

    step = np.roll(xy[tri], -1, axis=1) - xy[tri]
    lengths = np.linalg.norm(step, axis=2)
    if np.any(lengths <= 0) or not np.isfinite(probe).all():
        raise ValueError("invalid geometry or probe")
    tangent = step / lengths[:, :, None]
    area = probe[:, :, 4]
    weights = np.bincount(tri.ravel(), weights=area.ravel())[ids]
    if not np.all(weights > 0):
        raise ValueError("nonpositive total control area")
    result = {"id": ids, "x_um": xy[ids, 0], "y_um": xy[ids, 1]}
    for k, c in enumerate("eh"):
        mobility = probe[:, 0, 5+k] * 1e4
        flux = edge_currents(get(c+"Density"), get(c+"QuasiFermiPotential"),
                             mobility, lengths, c == "e")
        choices, single = reconstruct(tangent, flux, area, probe[:, :, 3], args.edge_cutoff)
        for mode, vector in choices.items():
            for j, axis in enumerate("xy"):
                values = (area * vector[:, j, None]).ravel()
                result[f"{c}_{mode}_{axis}_A_cm2"] = np.bincount(tri.ravel(), weights=values)[ids] / weights
    matrix = np.column_stack(list(result.values()))
    if not np.isfinite(matrix).all():
        raise ValueError("nonfinite reconstructed current")
    np.savetxt(args.output, matrix, delimiter=",", header=",".join(result), comments="")
    print(f"{len(ids)} nodes, {len(cells)} triangles, {single.sum()} with one active edge")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "vtu", "box", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--region", default="Silicon_1")
    parser.add_argument("--edge-cutoff", type=float, default=1e-12,
                        help="dimensionless geometry cutoff for this diagnostic only")
    options = parser.parse_args()
    if not np.isfinite(options.edge_cutoff) or options.edge_cutoff < 0:
        parser.error("edge cutoff must be finite and nonnegative")
    run(options)
