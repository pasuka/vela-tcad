"""Read-only comparison of one bias-matched TrenchGate VTU and DF-ISE snapshot.

Use the candidate contract for diagnostics only. The caller pairs snapshots
by bias and identifies the physical device and reference precision.
"""
import argparse
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from compare_sentaurus_tdr_tdx import decode_grd_element_nodes, iter_dat_datasets, parse_grd
from vela_sdevice.vtu import read_numeric_array

CONTRACT = ROOT / "configs/trenchgate_nmos_field_candidates.json"
DENSITY = {"eDensity", "hDensity"}
VECTOR = {"ElectricField", "eCurrentDensity", "hCurrentDensity"}
REQUIRED = DENSITY | VECTOR | {
    "ElectrostaticPotential", "eQuasiFermiPotential", "hQuasiFermiPotential",
    "eMobility", "hMobility", "srhRecombination", "AugerRecombination", "AvalancheGeneration",
}


def metrics(name, candidate, reference, rule, density_floor):
    a, b = candidate, reference
    if not all(v.ndim == 2 and v.size and np.isfinite(v).all() for v in (a, b)):
        raise ValueError(f"{name}: empty or nonfinite field")
    if a.shape[0] != b.shape[0]:
        raise ValueError(f"{name}: different node counts")
    if name in VECTOR:
        if b.shape[1] == 1:
            a = np.linalg.norm(a, axis=1, keepdims=True)
        elif b.shape[1] == 2 and a.shape[1] == 3 and np.all(a[:, 2] == 0):
            a = a[:, :2]
    elif a.shape[1] != 1:
        raise ValueError(f"{name}: expected a scalar")
    if a.shape != b.shape:
        raise ValueError(f"{name}: different component counts")
    absolute, relative = rule["absolute"], rule["relative"]
    if not (np.isfinite([absolute, relative, density_floor]).all()
            and absolute > 0 and relative > 0 and density_floor > 0):
        raise ValueError("Invalid tolerances")
    norm = lambda x: np.linalg.norm(x, axis=1)
    error, scale = norm(a - b), norm(b)
    if name in DENSITY:
        if np.any(a <= 0) or np.any(b <= 0):
            raise ValueError(f"{name}: nonpositive carrier density")
        if not np.isclose(absolute, relative * density_floor, rtol=1.e-14, atol=0.):
            raise ValueError("Density floor inconsistent with tolerances")
        limit = relative * np.maximum(scale, density_floor)
    else:
        limit = absolute + relative * scale
    ratio = error / limit
    if not np.isfinite(ratio).all():
        raise ValueError(f"{name}: invalid normalized errors")
    i = int(np.argmax(ratio))
    failed = int(np.count_nonzero(ratio > 1))
    denom = np.linalg.norm(scale)
    return dict(field=name, unit=rule["unit"], components=b.shape[1], nodes=len(b),
                active=int(np.count_nonzero(relative * scale >= absolute)),
                failed=failed, status="fail" if failed else "pass",
                peak_ratio=float(ratio[i]), p95_ratio=float(np.percentile(ratio, 95)),
                p99_ratio=float(np.percentile(ratio, 99)), worst_index=i,
                ref_norm=float(scale[i]), actual_norm=float(norm(a)[i]),
                abs_difference=float(error[i]), allowed=float(limit[i]),
                max_abs=float(error.max()), l2=float(np.linalg.norm(error) / denom) if denom else None)


def compare(mesh, vtu, native, config, expected_regions, *, field_controls=False):
    if set(config["fields"]) != REQUIRED:
        raise ValueError("Expected 13 distinct physical fields")
    xy = np.array([[p["x"], p["y"]] for p in mesh["nodes"]])
    cells = np.array([c["node_ids"] for c in mesh["triangles"]])
    vt = ET.parse(vtu).getroot()
    pts = np.array(read_numeric_array(vt.find(".//Points/DataArray"), vt)).reshape(-1, 3)
    tol = config["coordinate_tolerance_um"]
    np.testing.assert_allclose(pts[:, :2], xy, atol=tol, rtol=0, equal_nan=False)
    if np.any(pts[:, 2] != 0):
        raise ValueError("Expected a planar mesh")
    val = {}
    for element in vt.findall(".//PointData/DataArray"):
        name = element.get("Name")
        if name in REQUIRED:
            if name in val:
                raise ValueError(f"Duplicate point array {name}")
            val[name] = np.array(read_numeric_array(element, vt)).reshape(len(pts), -1)
    grid = parse_grd(native.with_suffix(".grd"))
    ref = {}
    for name, item in iter_dat_datasets(native.with_suffix(".dat")):
        if item["location"] == "vertex" and len(item["regions"]) == 1:
            key = item["regions"][0], name.replace("ImpactIonization", "AvalancheGeneration")
            if key[0] in expected_regions and key[1] in REQUIRED:
                if key in ref:
                    raise ValueError(f"Ambiguous native field {key}")
                ref[key] = np.array(item["values"]).reshape(-1, item["dimension"])
    regions = [r for r in mesh["regions"] if r["material"] == "Si"]
    if sorted(r["name"] for r in regions) != sorted(expected_regions) or not regions:
        raise ValueError("Unexpected transport regions")
    rows = []
    for region in regions:
        key = region["name"]
        t = cells[region["cell_ids"]]
        ng = np.array([decode_grd_element_nodes(grid["elements"][k], grid["edges"])
                       for k in grid["region_elements"][key]])
        ids, old = np.unique(t), np.unique(ng)
        np.testing.assert_allclose(np.array(grid["vertices"])[old], xy[ids],
                                   atol=tol, rtol=0, equal_nan=False)
        def topology(elements, nodes):
            return sorted(map(tuple, np.sort(np.searchsorted(nodes, elements), axis=1)))
        if topology(t, ids) != topology(ng, old):
            raise ValueError(f"{key}: triangle connectivity differs")
        for name, rule in config["fields"].items():
            row = metrics(name, val[name][ids], ref[key, name], rule, config["density_floor_cm3"])
            i = row.pop("worst_index")
            row.update(region=key, node=int(ids[i]), native_node=int(old[i]),
                       x_um=float(xy[ids[i], 0]), y_um=float(xy[ids[i], 1]))
            if name == "ElectricField" and field_controls:
                from diagnostics.trenchgate_field_controls import electric_field, grid_stencil
                potentials = np.stack([val["ElectrostaticPotential"][ids, 0],
                                       ref[key, "ElectrostaticPotential"][:, 0]])
                fields = electric_field(*grid_stencil(grid, key), potentials)
                for tag, field in zip(("vela_potential", "reference_potential"), fields):
                    control = metrics(name, field, ref[key, name], rule, config["density_floor_cm3"])
                    worst = control.pop("worst_index")
                    control.update(node=int(ids[worst]), native_node=int(old[worst]))
                    row[tag] = control
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("vtu", type=Path)
    parser.add_argument("native", type=Path, help="DF-ISE .dat file with matching .grd")
    parser.add_argument("--diode", action="store_true")
    parser.add_argument("--field-controls", action="store_true",
                        help="Also report fields reconstructed from both potentials, without changing exit status")
    args = parser.parse_args()
    regions = ["Silicon_1"] if args.diode else ["Silicon_1", "PolySilicon_1"]
    rows = compare(json.loads(args.mesh.read_text()), args.vtu, args.native,
                   json.loads(CONTRACT.read_text()), regions, field_controls=args.field_controls)
    print(json.dumps(rows, allow_nan=False, indent=2))
    return int(any(r["failed"] for r in rows))


if __name__ == "__main__":
    sys.exit(main())
