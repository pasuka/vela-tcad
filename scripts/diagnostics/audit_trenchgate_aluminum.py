"""Check the independent grounded Al block against actual TrenchGate Newton frames.

Use the original (unprojected) mesh, an Aluminum material parameter export,
and the scale calibration from audit_trenchgate_study. Voltages are relative
to the single grounded source pad. This audit does not model floating metals.
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from audit_trenchgate_study import load


def metal_block(mesh, resistivity):
    # Use geometry and contact ownership only, without consulting the reference
    # matrix. Metallic and dielectric vertices can share an electrostatic row.
    regions = {r["id"]: r["material"] for r in mesh["regions"]}
    cells = mesh["triangles"]
    triangles = [c["node_ids"] for c in cells if regions[c["region_id"]] == "Aluminum"]
    metal = {i for tri in triangles for i in tri}
    retained = {i for c in cells if regions[c["region_id"]] != "Aluminum" for i in c["node_ids"]}
    semiconductor = {i for c in cells if regions[c["region_id"]] in ("Si", "PolySilicon")
                     for i in c["node_ids"]}
    pads = {c["name"]: metal.intersection(c["node_ids"]) for c in mesh["contacts"]}
    if not pads.get("source") or any(pads[k] for k in pads if k != "source"):
        raise ValueError("expected one grounded electrode on aluminum")
    free = sorted(metal - pads["source"])
    if not free or semiconductor.intersection(free):
        raise ValueError("unanchored injection sites require a device-to-metal current block")
    nodes = sorted(metal)
    index = {node: j for j, node in enumerate(nodes)}
    points = {r["id"]: [r["x"], r["y"]] for r in mesh["nodes"]}
    sheet = np.zeros((len(nodes), len(nodes)))
    for tri in triangles:
        edges = np.array([points[n] for n in tri])
        edges = np.roll(edges, 1, axis=0) - np.roll(edges, -1, axis=0)
        twice_area = abs(np.linalg.det(edges[:2]))
        if not np.isfinite(twice_area) or twice_area <= 0:
            raise ValueError("degenerate aluminum triangle")
        ids = [index[n] for n in tri]
        # Conductance per micrometer of depth, in S/um.
        sheet[np.ix_(ids, ids)] += (1e-4 / resistivity) * (edges @ edges.T) / (2 * twice_area)
    np.testing.assert_allclose(sheet.sum(axis=1), 0, atol=1e-13 * abs(sheet).max())
    ix = [index[n] for n in free]
    block = sheet[np.ix_(ix, ix)]
    np.linalg.cholesky(block)
    return free, sorted(retained.intersection(free)), block, len(triangles), len(pads["source"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("data", "original", "aluminum_par", "calibration", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("frames", nargs="+", type=int)
    args = parser.parse_args()
    mesh = json.loads(args.original.read_text())
    drain, = [c for c in mesh["contacts"] if c["name"] == "drain"]
    text = args.aluminum_par.read_text()
    section, = re.findall(r"(?ms)^\s*Resistivity\s*\{([^}]*)\}", text)
    values = dict(re.findall(r"(?m)^\s*(Resist0|TempCoef2?)\s*=\s*([-+0-9.eE]+)", section))
    delta = 300. - 273.
    rho = float(values["Resist0"]) * (1 + delta * (float(values["TempCoef"])
                                                   + delta * float(values["TempCoef2"])))
    if not np.isfinite(rho) or rho <= 0:
        raise ValueError("invalid resistivity")
    free, interface, block, cells, pads = metal_block(mesh, rho)
    vt, ni, pi = json.loads(args.calibration.read_text())["scales"]
    if not (vt > 0 and ni == pi and ni > 0):
        raise ValueError("invalid unit calibration")
    # The calibrated native current unit per um is q * ni * 1e-4 in this deck.
    q = 1.602192e-19
    expected = block * (vt / (q * ni * 1e-4))
    keys = [(1, i) for i in free]
    keyset = set(keys)
    binding = {((0, i), (1, i)): -1. for i in interface}
    report = dict(temperature_K=300, resistivity_ohm_cm=rho, cells=cells, pads=pads,
                  independent=len(free), poisson_links=len(binding),
                  metal_nnz=int(np.count_nonzero(block)), frames=[])
    for index in args.frames:
        frame, _ = load(args, index, drain)
        matrix = frame["matrix"]
        anchor = (1, min(drain["node_ids"]))
        if {k for k in frame["variables"] if k[0] == 1} != keyset | {anchor}:
            raise ValueError("unmapped quasi-Fermi variables")
        coupling = {(i, j): v for (i, j), v in matrix.items()
                    if v and ((i in keyset) != (j in keyset))}
        if coupling != binding:
            raise ValueError("unexpected injection or potential binding")
        actual = np.array([[matrix.get((i, j), 0.) for j in keys] for i in keys])
        np.testing.assert_array_equal(actual != 0, expected != 0)
        error = np.abs(actual - expected)
        nonzero = expected != 0
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=0)
        # Solve with the calculated conductance, including the actual input
        # potential. No source current enters a free metal node in this layout.
        phi = np.array([frame["variables"][k] for k in keys])
        rhs = -(expected @ phi)
        step = np.linalg.solve(expected, rhs)
        np.testing.assert_allclose(rhs, [frame["rhs1"][k] for k in keys], atol=0, rtol=1e-10)
        np.testing.assert_allclose(step, [frame["solution"][k] for k in keys], atol=0, rtol=1e-10)
        report["frames"].append(dict(index=index,
            max_relative_error=float(np.max(error[nonzero] / abs(expected[nonzero]))),
            max_drop_V=float(np.max(abs(phi)) * vt), max_update_V=float(np.max(abs(step)) * vt)))
    with args.output.open("x") as f:
        json.dump(report, f, indent=2, allow_nan=False)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
