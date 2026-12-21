"""Self-consistent TrenchGate NMOS regressions using external paired field packs."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from diagnostics.compare_trenchgate_nmos_fields import CONTRACT, REQUIRED, metrics
from diagnostics.trenchgate_field_controls import avalanche_review
from vela_sdevice.vtu import read_numeric_array

COUNTS = {"diode": 51, "idvg": 41, "idvd": 41, "bvds": 47}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def simulate(case, data, launcher, directory):
    bv = case == "bvds"
    command = json.loads((data / "command.json").read_text())
    for name, expected in command["files"].items():
        src = data / "cmd" / name
        require(Path(name).name == name and digest(src) == expected, f"Invalid input {name}")
        shutil.copyfile(src, directory / name)
    env = dict(os.environ, VELA_BIN=str(launcher.parent), VELA_PYTHON=sys.executable,
               VELA_LINEAR_SOLVER="sparse_lu" if bv else "umfpack",
               VELA_LINEAR_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    args = command["args"]
    cmd = "diode.cmd" if case == "diode" else "mos.cmd"
    require(args[-1] == cmd and "--check" not in args, "Expected numerical CMD run")
    log = directory / "sd-sim.log"
    with log.open("w") as out:
        proc = subprocess.run([launcher, *args], cwd=directory, env=env,
                              stdout=out, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{case} sd-sim failed\n{log.read_text()[-1600:]}")
    work = directory / (Path(cmd).stem + "_vela")
    manifest = json.loads((work / "run_manifest.json").read_text())
    expected = 4 if bv else 3 if case == "diode" else 5
    require(manifest["exit_code"] == 0 and len(manifest["stages"]) == expected and
            all(step["runner_exit_code"] == 0 for step in manifest["stages"]), "Incomplete sd-sim run")
    if bv:
        require(all(step["reported_arithmetic_precision"] == "extended80"
                    for step in manifest["stages"]), "Expected extended80 stages")
        deck = json.loads((work / "out.json").read_text())
    else:
        for index in range(expected):
            deck = json.loads((work / f"simulation_stage{index:02d}.json").read_text())
            with (work / deck["output_csv"]).open() as handle:
                steps = list(csv.DictReader(handle))
            require(steps and steps[-1]["converged"] == "1" and
                    abs(float(steps[-1]["bias_V"]) - float(deck["sweep"]["stop"])) < 1.e-8,
                    f"Missing converged endpoint in stage {index}")
    require(deck["sweep"].get("vtk_average_box_electric_field") is True, "Missing field activation")
    return work, deck


def terminal_curve(case, data, points, steps):
    """All current limits use A per micrometer, irrespective of AreaFactor."""
    bv = case == "bvds"
    if not bv:
        reference = json.loads((data / "iv.json").read_text())
        require(len(reference) == len(points), "Incomplete IV reference")
    result = []
    for k, point in enumerate(points):
        v = point["bias"]
        if bv:
            actual, expected = float(steps[k]["current_A_per_um"]), point["IdEP"]
            inner = float(steps[k]["inner_V"])
            require(abs(inner - point["innerEP"]) <= 1.e-6, "BVDS inner voltage mismatch")
            limit = 1.e-17 + 1.e-5 * abs(expected)
        else:
            row, = [x for x in steps if x["converged"] == "1" and abs(float(x["bias_V"]) - v) < 1.e-8]
            electrode = "anode" if case == "diode" else "drain"
            actual = float(row[f"contact_{electrode}_total_A_per_um"])
            voltage, current = reference[k]
            require(abs(voltage - v) < 1.e-8, "IV bias mismatch")
            expected = current / (1 if case == "diode" else 5.e5)
            limit = 1.e-12 + 1.e-5 * abs(expected)
        error = abs(actual - expected)
        require(math.isfinite(error) and error <= limit, f"IV error at {v} V: {error} A/um")
        result.append(dict(bias=v, actual_A_per_um=actual, reference_A_per_um=expected,
                           error_A_per_um=error, limit_A_per_um=limit))
    if bv:
        require(result[-1]["actual_A_per_um"] >= 2.e-10, "BVDS current criterion not reached")
    elif case == "idvd":
        require(result[1]["actual_A_per_um"] > 0, "Invalid on-state resistance")
    elif case == "idvg":
        require(result[-1]["actual_A_per_um"] > result[0]["actual_A_per_um"], "Invalid gate transfer")
    return result


def electrical_metrics(case, curve, review=()):
    """Use the sampling and units of summarize_trenchgate_reference.py."""
    bias = np.array([row["bias"] for row in curve], dtype=float)
    require(np.all(np.diff(bias) > 0), "Unordered IV curve")

    def extract(source):
        current = np.array([row[source + "_A_per_um"] for row in curve], dtype=float)
        require(np.isfinite(current).all(), "Invalid terminal curve")
        if case != "diode":
            current *= 5.e5

        def crossing(x, level):
            indices = np.flatnonzero(current >= level)
            require(len(indices) > 0 and indices[0] > 0, "Unbracketed current criterion")
            i = int(indices[0])
            if case == "bvds":
                require(i == len(current) - 1, "Unexpected first BVDS crossing")
            return float(np.interp(level, current[i-1:i+1], x[i-1:i+1]))

        if case == "idvg":
            return {"Vth_30mA_V": crossing(bias, .03), "gm_peak_S": float(max(np.gradient(current, bias)))}
        if case == "idvd":
            require(bias[0] <= .3 <= bias[1] and current[1] > current[0], "Invalid Ron interval")
            return {"Ron_0p3V_ohm": float((bias[1] - bias[0]) / (current[1] - current[0]))}
        if case == "diode":
            return {"Vf_100uA_per_um_V": crossing(bias, 1.e-4)}
        field = "inner" if source == "actual" else "innerEP"
        volts = [row[field] for row in review if row["region"] == "Silicon_1"]
        require(len(volts) == len(curve), "Incomplete BVDS inner voltage series")
        return {"BVDS_100uA_V": crossing(volts, 1.e-4)}

    actual, ref = extract("actual"), extract("reference")
    result = []
    for key, value in actual.items():
        require(all(math.isfinite(x) and x > 0 for x in (value, ref[key])), f"Invalid {key}")
        result.append(dict(metric=key, actual=value, reference=ref[key],
                           absolute_error=abs(value - ref[key]), relative_error=abs(value / ref[key] - 1)))
    return result


def audit(case, data, work, deck, report):
    contract = json.loads(CONTRACT.read_text())
    require(set(contract["fields"]) == REQUIRED, "Incomplete field contract")
    mesh = json.loads((work / "mesh.json").read_text())
    xy = np.array([(p["x"], p["y"]) for p in mesh["nodes"]])
    cells = np.array([c["node_ids"] for c in mesh["triangles"]])
    regions = {r["name"]: np.unique(cells[r["cell_ids"]]) for r in mesh["regions"]
               if r["material"] == "Si"}
    expected = {"Silicon_1"} if case == "diode" else {"Silicon_1", "PolySilicon_1"}
    require(set(regions) == expected, "Unexpected transport regions")
    if case != "diode":
        require(mesh.get("field_geometry", {}).get("extra_triangles"), "Missing conductor geometry")
    points = json.loads((data / "reference.json").read_text())
    bv = case == "bvds"
    require(len(points) == COUNTS[case] and all(a["bias"] < b["bias"]
            for a, b in zip(points, points[1:])), "Incomplete or unordered bias series")
    if bv:
        steps = [json.loads(line) for line in (work / "out.csv.precision.jsonl").read_text().splitlines()]
        require(len(steps) == len(points), "Incomplete extended80 trajectory")
    else:
        with (work / deck["output_csv"]).open() as handle:
            steps = list(csv.DictReader(handle))
    rows = []
    review = []
    for k, point in enumerate(points, 1):
        bias = point["bias"]
        base = deck["sweep"]["vtk_prefix"]
        if bv:
            i = k - 1
            step = steps[i]
            require(abs(float(step["supply_V"]) - bias) < 1.e-8, "Supply mismatch")
            path = work / f"{base}_{k:06d}.vtu"
        else:
            i, = [j for j, step in enumerate(steps) if step["converged"] == "1"
                  and abs(float(step["bias_V"]) - bias) < 1.e-8]
            path, = work.glob(f"{base}_{i:04d}_*V.vtu")
        root = ET.parse(path).getroot()
        attrs = {e.get("Name"): e.text.strip() for e in root.findall(".//FieldData/DataArray")}
        require(int(attrs["PointIndex"]) == i, "VTU index mismatch")
        if bv:
            require(abs(float(attrs["drain_OuterVoltage_V"]) - bias) < 1.e-8 and
                    abs(float(attrs["drain_InnerVoltage_V"]) - float(step["inner_V"])) < 1.e-8,
                    "VTU drain mismatch")
        else:
            require(int(attrs["Converged"]) == 1 and abs(float(attrs["Bias_V"]) - bias) < 1.e-8,
                    "VTU bias mismatch")
        pts = np.asarray(read_numeric_array(root.find(".//Points/DataArray"), root)).reshape(-1, 3)
        require(np.all(pts[:, 2] == 0), "Expected 2D geometry")
        np.testing.assert_allclose(pts[:, :2], xy, rtol=0, atol=contract["coordinate_tolerance_um"],
                                   equal_nan=False)
        actual = {}
        for el in root.findall(".//PointData/DataArray"):
            name = el.get("Name")
            if name in REQUIRED:
                require(name not in actual, f"Duplicate {name}")
                actual[name] = np.asarray(read_numeric_array(el, root)).reshape(len(xy), -1)
        require(set(actual) == REQUIRED, f"Missing arrays in {path}")
        ref = data / f"point-{k:02d}.npz"
        require(digest(ref) == point["sha256"], f"Bad reference digest at {bias}")
        with np.load(ref, allow_pickle=False) as z:
            for reg, ids in regions.items():
                np.testing.assert_array_equal(z[reg + "/ids"], ids)
                for name, rule in contract["fields"].items():
                    a = actual[name][ids]
                    b = z[reg + "/" + name]
                    tag = "DP"
                    if bv and name == "AvalancheGeneration":
                        ep, hi = z[reg + "/ep"], z[reg + "/hi"]
                        require(a.shape == b.shape == ep.shape == hi.shape == (len(ids), 1),
                                "Invalid avalanche layout")
                        checks = avalanche_review(a[:, 0], b[:, 0], ep[:, 0], hi[:, 0], rule)
                        info = dict(bias=bias, region=reg, inner=float(step["inner_V"]),
                                    current=float(step["current_A_per_um"]),
                                    **{f: point[f] for f in ("innerDP", "innerEP", "inner128", "IdEP")})
                        require(all(math.isfinite(x) for x in info.values() if x != reg),
                                "Invalid terminal data")
                        for key, value in checks.items():
                            if value.dtype == bool:
                                info[key] = int(value.sum())
                            else:
                                info[key + "_peak"] = float(value.max())
                                info[key + "_failed"] = int((value > 1).sum())
                        review.append(info)
                        tag, b = "EP80", ep
                    result = metrics(name, a, b, rule, contract["density_floor_cm3"])
                    node = ids[result.pop("worst_index")]
                    rows.append(dict(bias=bias, region=reg, reference=tag, node=int(node),
                                     x_um=xy[node, 0], y_um=xy[node, 1], **result))

    def save(suffix, values):
        with (report / f"{case}-{suffix}.csv").open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=values[0])
            writer.writeheader()
            writer.writerows(values)

    save("fields", rows)
    curve = terminal_curve(case, data, points, steps)
    save("iv", curve)
    save("metrics", electrical_metrics(case, curve, review))
    if bv:
        save("precision", review)
        require(len(review) == 2 * len(points), "Missing precision comparisons")
        require(all(r["ep_higher_failed"] == 0 and r["vela_higher_failed"] == 0 and
                    r["dp_failed"] == r["precision_sensitive"] for r in review),
                "Unqualified avalanche reference or unexplained DP failure")
    require(len(rows) == 13 * len(expected) * len(points), "Incomplete coverage")
    failed = [r for r in rows if r["failed"]]
    print(case, "groups", len(rows), "failed", len(failed), "worst",
          max(rows, key=lambda row: row["peak_ratio"]))
    require(not failed, f"Failed field comparisons: {failed[:2]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=COUNTS, required=True)
    parser.add_argument("--launcher", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--keep-run", type=Path)
    args = parser.parse_args()
    args.report.mkdir(parents=True, exist_ok=True)
    data = args.data.resolve() / args.case

    def run(work):
        output, deck = simulate(args.case, data, args.launcher.resolve(), work)
        audit(args.case, data, output, deck, args.report)

    if args.keep_run:
        args.keep_run.mkdir(parents=True, exist_ok=False)
        run(args.keep_run.resolve())
    else:
        with tempfile.TemporaryDirectory(dir=args.report, prefix=args.case + "-") as tmp:
            run(Path(tmp).resolve())


if __name__ == "__main__":
    main()
