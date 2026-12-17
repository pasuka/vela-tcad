"""Measure last-bit sensitivity of failed TrenchGate continuity rows.

Run with a solved-equation newton_carrier_term_probe config and the same
runner/environment as the sweep. Each evaluation uses a private HDF5 copy.
No Newton step, reference field or changed pass threshold is involved.
"""
import argparse
import csv
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import tempfile

import h5py


def read_rows(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_id = {int(r["node_id"]): r for r in rows}
    if not rows or len(by_id) != len(rows):
        raise ValueError("empty or duplicate probe rows")
    return by_id


def terms(row, carrier):
    def value(key):
        x = float(row[carrier + "_" + key])
        if not math.isfinite(x):
            raise ValueError("nonfinite probe field")
        return x
    source = max(abs(value("impact")), abs(value("recombination")))
    return value("residual"), value("flux_abs_sum"), source, value("impact")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    runner = args.runner.resolve(strict=True)
    base = args.config.resolve().parent
    cfg = json.loads(args.config.read_text())
    if (cfg["simulation_type"] != "newton_carrier_term_probe"
            or not cfg["carrier_term_probe"]["solved_equation_terms"]):
        raise ValueError("expected solved equation terms")
    gate = cfg["solver"]["carrier_row_convergence"]
    if gate["min_source_scale_fraction"] != 0:
        raise ValueError("expected absolute source threshold")
    state = base / cfg["state_file"]
    with h5py.File(state) as f:
        meta = json.loads(f.attrs["metadata_json"])
        if "population_psi_low_V" in f["fields"]:
            raise ValueError("expected uncompensated population coordinates")
    scale = meta["population_concentration_m3_per_internal"]
    fields = {
        "psi": ("population_psi_normalized", "psi", meta["population_potential_scale_V"]),
        "n": ("population_electrons_internal", "electrons_m3", scale),
        "p": ("population_holes_internal", "holes_m3", scale),
    }
    if set(meta["authoritative_fields"]) != {v[0] for v in fields.values()}:
        raise ValueError("archive does not use the requested coordinates")

    def evaluate(node=None, field=None, direction=None):
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            work = Path(tmp)
            probe = dict(cfg)
            for key in ("mesh_file", "materials_file", "node_doping_file"):
                probe[key] = str(base / cfg[key])
            probe.update(state_file="copy.h5", output_csv="terms.csv")
            shutil.copyfile(state, work / "copy.h5")
            delta = 0.0
            if node is not None:
                name, physical, factor = fields[field]
                with h5py.File(work / "copy.h5", "r+") as f:
                    raw = f["fields"][name]
                    old = float(raw[node])
                    new = math.nextafter(old, math.copysign(math.inf, direction))
                    if not math.isfinite(new) or (field != "psi" and new <= 0):
                        raise ValueError("invalid perturbed coordinate")
                    raw[node] = new
                    f["fields"][physical][node] = new * factor
                    delta = new - old
            (work / "probe.json").write_text(json.dumps(probe))
            subprocess.run([str(runner), "--config", "probe.json"], cwd=work,
                           stdout=subprocess.DEVNULL, check=True)
            return read_rows(work / "terms.csv"), delta

    original, _ = evaluate()
    failures = {}
    for node, row in original.items():
        for carrier in ("electron", "hole"):
            if not int(row[carrier + "_continuity_active"]):
                continue
            residual, flux, source, impact = terms(row, carrier)
            limit = gate["eps_row"] * max(flux, source, gate["scale_floor"])
            if source >= gate["min_source_scale"] and abs(residual) > limit:
                failures.setdefault(node, []).append((carrier, residual, limit, impact))
    if not failures:
        raise ValueError("no failing carrier rows to probe")

    def perturb(task):
        node, field, sign = task
        data, delta = evaluate(*task)
        result = []
        for carrier, r0, limit, impact0 in failures[node]:
            r, _, _, impact = terms(data[node], carrier)
            result.append((node, carrier, field, sign, delta, r0, r, limit,
                           abs(r - r0) / limit, impact0, impact))
        return result

    tasks = [(n, k, s) for n in failures for k in fields for s in (-1, 1)]
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(perturb, tasks))
    with args.output.open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["node", "carrier", "field", "direction", "delta_internal",
                         "original", "perturbed", "original_limit", "change_over_limit",
                         "original_impact", "perturbed_impact"])
        for group in rows:
            writer.writerows(group)
    print(len(failures), "nodes,", len(tasks), "one-coordinate perturbations")


if __name__ == "__main__":
    main()
