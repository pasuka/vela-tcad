"""Audit TrenchGateNMOS BV accepted points with the original 2-D load line."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


WIDTH_UM = 5e5
RESISTANCE_OHM_UM = 1e13
STOP_A = 1e-4


def read_sweep(path, snapshot=False):
    """Keep the reported current for BreakCriteria and audit the circuit separately."""
    points, residuals, checks = [], [], []
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
        if snapshot and rows and None in rows[-1].values():
            rows.pop()  # Last record may still be buffered by a live job.
        for row in rows:
            if row["converged"] != "1":
                continue
            if float(row["series_resistance_ohm_um"]) != RESISTANCE_OHM_UM:
                raise ValueError("unexpected resistance")
            if row["current_contact"] != "drain":
                raise ValueError("expected drain current")
            outer = float(row["outer_voltage_V"])
            inner = float(row["inner_voltage_V"])
            points.append([outer, inner, WIDTH_UM * float(row["current_total_A_per_um"])])
            diagnostics = json.loads(row.get("validation_diagnostics") or "{}") or {}
            actual = diagnostics.get("actual_load_line_residual_V")
            current = diagnostics.get("directed_circuit_current_A_per_um")
            if current is not None:
                backsub = inner + RESISTANCE_OHM_UM * float(current) - outer
                if actual is None:
                    actual = backsub
                checks.append(backsub - float(actual))
            if actual is not None:
                residuals.append(float(actual))
    for values in (residuals, checks):
        if values and (len(values) != len(points) or not np.isfinite(values).all()):
            raise ValueError("incomplete or nonfinite circuit diagnostics")
    return np.asarray(points), residuals, checks


def read_accepted(path, snapshot):
    return read_sweep(path, snapshot)[0]


def audit_sweep(path, snapshot=False):
    points, residuals, checks = read_sweep(path, snapshot)
    summary = metrics(points)
    summary["max_abs_report_backsub_V"] = summary["max_abs_load_error_V"]
    if residuals:
        summary["max_abs_load_error_V"] = max(map(abs, residuals))
        summary["load_error_source"] = "circuit"
    else:
        summary["load_error_source"] = "reported_current_only"
    if checks:
        summary["max_abs_circuit_check_difference_V"] = max(map(abs, checks))
    return points, summary


def crossings(a, axis, target):
    # Never sort by inner voltage or current. Preserve snapback and all branches.
    for k, p in enumerate(a):
        if p[axis] == target:
            yield k, p
        if k and min(a[k-1, axis], p[axis]) < target < max(a[k-1, axis], p[axis]):
            t = (target - a[k-1, axis]) / (p[axis] - a[k-1, axis])
            yield k, a[k-1] + t * (p - a[k-1])


def metrics(a):
    if not len(a) or not np.isfinite(a).all() or (np.diff(a[:, 0]) < 0).any():
        raise ValueError("expected finite samples ordered by increasing outer voltage")
    hit = np.flatnonzero(abs(a[:, 2]) >= STOP_A)
    drop = RESISTANCE_OHM_UM * (a[:, 2] / WIDTH_UM)
    return dict(samples=len(a), last=a[-1].tolist(), max_abs_load_error_V=max(abs(a[:, 0] - a[:, 1] - drop)),
                first_crossing=a[hit[0]].tolist() if hit.size else None,
                at_positive_stop_interpolated=[p.tolist() for k, p in crossings(a, 2, STOP_A)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("reference", type=Path, help="BV.csv from summarize_trenchgate_reference.py")
    ap.add_argument("stage", type=Path, help="Vela coupled load-line stage CSV")
    ap.add_argument("output", type=Path)
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--snapshot", action="store_true", help="ignore a partial final row from a running solver")
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    a = np.loadtxt(args.reference, delimiter=",", skiprows=1, ndmin=2)[:, :3]
    b, audit = audit_sweep(args.stage, args.snapshot)
    result = {"snapshot": args.snapshot, "columns": ["outer_V", "inner_V", "total_A"], "native": metrics(a), "vela": audit}
    with (args.output / "matched.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["match", "native_index", "vela_upper_index", "native_outer_V", "native_inner_V",
                         "native_A", "vela_outer_V", "vela_inner_V", "vela_A"])
        for axis, name in enumerate(result["columns"]):
            for k, point in enumerate(a):
                for upper, match in crossings(b, axis, point[axis]):
                    writer.writerow([name, k, upper, *point, *match])
    (args.output / "audit.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    if args.plot:
        import matplotlib.pyplot as plt
        fig, panels = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
        for axis, panel in enumerate(panels):
            for data, marker, label in ((a, ".-", "Sentaurus"), (b, "o-", "Vela diagnostic")):
                panel.plot(data[:, axis], abs(data[:, 2]), marker, mfc="none", ms=4, label=label)
            panel.set_xscale("symlog", linthresh=.05)
            panel.set_yscale("symlog", linthresh=1e-12)
            panel.set(xlabel=["Outer voltage (V)", "Inner voltage (V)"][axis], ylabel="Absolute drain current (A)")
            panel.axhline(STOP_A, color="gray", ls="--", label="Stop current")
            panel.legend()
            panel.grid(alpha=.2)
        fig.savefig(args.output / "comparison.png", dpi=160)


if __name__ == "__main__":
    main()
