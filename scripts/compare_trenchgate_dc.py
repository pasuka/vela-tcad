"""Compare an aligned DC sweep and endpoint silicon fields in DF-ISE and VTU."""
import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from compare_sentaurus_tdr_tdx import iter_dat_datasets, parse_grd
from vela_sdevice.plt import read_plt_document
from vela_sdevice.vtu import read_numeric_array


def samples(path, swept, terminal):
    names, rows = read_plt_document(path.read_text())
    result = np.array([[r[swept]["outer_voltage_V"], r[terminal]["total_current_A_per_um"],
                        sum(r[k]["total_current_A_per_um"] for k in names)] for r in rows])
    if not len(rows) or not np.isfinite(result).all():
        raise ValueError(f"invalid samples in {path}")
    return result.T


def summary(values):
    return dict(zip(("p50", "p95", "p99", "max"), np.percentile(values, [50, 95, 99, 100]).tolist()))


def fields(mesh, grid, vtu, output, original=None, *, export_all=False):
    root = ET.parse(vtu).getroot()
    pts = np.asarray(read_numeric_array(root.find(".//Points/DataArray"), root)).reshape(-1, 3)[:, :2]
    xy = np.array([(n["x"], n["y"]) for n in mesh["nodes"]])
    np.testing.assert_allclose(pts, xy, atol=1e-12, rtol=0)
    vertices = np.asarray(parse_grd(grid)["vertices"])
    native_ids = np.arange(len(vertices))
    if original is not None:
        np.testing.assert_allclose(vertices, [(n["x"], n["y"]) for n in original["nodes"]],
                                   atol=1e-12, rtol=0)
        native_ids = np.array(sorted({i for t in original["triangles"]
                                      if original["regions"][t["region_id"]]["material"] != "Aluminum"
                                      for i in t["node_ids"]}))
        for region in mesh["regions"]:
            source = next(r for r in original["regions"] if r["name"] == region["name"])
            native_cells = [original["triangles"][i]["node_ids"] for i in source["cell_ids"]]
            mapped = [native_ids[mesh["triangles"][i]["node_ids"]] for i in region["cell_ids"]]
            np.testing.assert_array_equal(mapped, native_cells)
    np.testing.assert_allclose(vertices[native_ids], xy, atol=1e-12, rtol=0)
    incident = [[] for _ in xy]
    regions = {}
    for region in mesh["regions"]:
        if region["material"] != "Si":
            continue
        nodes = set()
        for cell in region["cell_ids"]:
            for i in mesh["triangles"][cell]["node_ids"]:
                nodes.add(i)
                incident[i].append(cell)
        regions[region["name"]] = sorted(nodes)
    data = {e.get("Name"): np.asarray(read_numeric_array(e, root)).reshape(len(xy), -1)
            for e in root.findall(".//PointData/DataArray")}
    results = {}
    for label, item in iter_dat_datasets(grid.with_suffix(".dat")):
        name = {"ImpactIonization": "AvalancheGeneration"}.get(label, label)
        if name not in data or len(item["regions"]) != 1 or item["regions"][0] not in regions:
            continue
        region = item["regions"][0]
        ids = np.array(regions[region])
        native = np.asarray(item["values"]).reshape(len(ids), item["dimension"])
        actual = data[name][ids]
        vector_error = None
        if native.shape[1] > 1 and actual.shape[1] >= native.shape[1]:
            delta = actual.copy()
            delta[:, :native.shape[1]] -= native
            vector_error = np.linalg.norm(delta, axis=1)
        if native.shape[1] > 1:
            native = np.linalg.norm(native, axis=1, keepdims=True)
        if actual.shape[1] > 1:
            actual = np.linalg.norm(actual, axis=1, keepdims=True)
        err = abs(actual[:, 0] - native[:, 0])
        ref = native[:, 0]
        if not np.isfinite(err).all():
            raise ValueError(f"nonfinite {name}")
        density = name in ("eDensity", "hDensity")
        if density:
            err /= np.maximum(abs(ref), 1e7)
        worst = int(ids[err.argmax()])
        result = dict(summary(err), metric="relative_1e7" if density else "absolute",
                      node=worst, native_node=int(native_ids[worst]), xy_um=xy[worst].tolist(), cells=incident[worst],
                      net_cm3=float(data["DopingConcentration"][worst, 0]),
                      native=float(ref[err.argmax()]), vela=float(actual[err.argmax(), 0]))
        if vector_error is not None:
            i = int(ids[vector_error.argmax()])
            result["metric"] = "magnitude_absolute"
            result["vector_difference_norm"] = dict(
                summary(vector_error), node=i, native_node=int(native_ids[i]), xy_um=xy[i].tolist(),
                cells=incident[i], net_cm3=float(data["DopingConcentration"][i, 0]))
        if density:
            bins = [0, 1e7, 1e12, 1e15, 1e18, np.inf]
            result["bins"] = {}
            for lo, hi in zip(bins, bins[1:]):
                selected = err[(ref >= lo) & (ref < hi)]
                if len(selected):
                    result["bins"][f"[{lo:g},{hi:g})"] = dict(summary(selected), count=len(selected))
        if density or export_all:
            if any(not part or "/" in part or "\\" in part for part in (region, name)):
                raise ValueError("invalid field file name")
            metric = "relative" if density else "absolute"
            np.savetxt(output / f"{region}-{name}.csv", np.c_[ids, xy[ids], ref, actual, err],
                       delimiter=",", header=f"id,x_um,y_um,native,vela,{metric}", comments="")
        results.setdefault(region, {})[name] = result
    for region in regions:
        if not {"eDensity", "hDensity", "ElectrostaticPotential"} <= results.get(region, {}).keys():
            raise ValueError(f"missing primary fields for {region}")
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("native", "candidate", "grid", "mesh", "vtu", "output"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--swept", default="anode")
    ap.add_argument("--terminal", default="anode")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--export-all", action="store_true", help="save per-node errors for all matched fields")
    ap.add_argument("--projected-from", type=Path, help="original mesh.json before ideal Al projection")
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    x, y, k = samples(args.native, args.swept, args.terminal)
    v, z, l = samples(args.candidate, args.swept, args.terminal)
    np.testing.assert_allclose(x, v, atol=1e-9, rtol=0)
    np.savetxt(args.output / "curve.csv", np.c_[x, y, z, z-y, k, l], delimiter=",",
               header="V,native_I,vela_I,delta_I,native_KCL,vela_KCL", comments="")
    result = dict(samples=len(x), endpoint_V=x[-1], native=y[-1], vela=z[-1],
                  max_abs_current_error=max(abs(y-z)), max_abs_kcl=max(abs(l)),
                  fields=fields(json.loads(args.mesh.read_text()), args.grid, args.vtu, args.output,
                                json.loads(args.projected_from.read_text()) if args.projected_from else None,
                                export_all=args.export_all))
    requested = {"ElectrostaticPotential", "eDensity", "hDensity", "eQuasiFermiPotential",
                 "hQuasiFermiPotential", "ElectricField", "eMobility", "hMobility", "eCurrentDensity",
                 "hCurrentDensity", "srhRecombination", "AugerRecombination", "AvalancheGeneration"}
    result["missing"] = {name: sorted(requested.difference(data)) for name, data in result["fields"].items()}
    (args.output / "errors.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    if args.plot:
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), constrained_layout=True)
        ax, diff, ec, hc = axes.flat
        unit = "A" if args.projected_from else "A/um"
        ax.plot(x, y, "-", label="Sentaurus V-2024.03")
        ax.plot(x, z, "o", mfc="none", ms=4, label="Vela (projected)" if args.projected_from else "Vela")
        ax.set(xlabel="Bias (V)", ylabel=f"Current ({unit})")
        ax.legend()
        diff.plot(x, z-y, color="#ad4128")
        diff.set(xlabel="Bias (V)", ylabel=f"Vela minus Sentaurus ({unit})")
        for panel, name in ((ec, "eDensity"), (hc, "hDensity")):
            for region in result["fields"]:
                a = np.loadtxt(args.output / f"{region}-{name}.csv", delimiter=",", skiprows=1)
                panel.semilogx(np.maximum(a[:, 5], 1e-16)[np.argsort(a[:, 5])],
                               np.arange(1, len(a)+1)/len(a), label=region)
            panel.legend()
            panel.set(xlabel=name + " relative error (floor 1e7 / cm^3)", ylabel="Cumulative fraction")
        for panel in axes.flat:
            panel.grid(alpha=.2)
        fig.savefig(args.output / "comparison.png", dpi=160)


if __name__ == "__main__":
    main()
