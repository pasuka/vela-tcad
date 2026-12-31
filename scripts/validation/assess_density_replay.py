"""Evaluate a continuity-triggered density replay policy on an accepted DC stage."""

import argparse
import csv
import json
import math
from pathlib import Path

if __package__:
    from .capture_density_baseline import convergence
else:
    from capture_density_baseline import convergence


def assess(solver, points):
    """Report first observed failure without changing the solver or any checkpoint."""
    if (solver.get("state_variables") != "potential_density"
            or solver.get("primary_variable_coordinates") != "unit"
            or solver.get("compensated_population_state", False)):
        raise ValueError("Expected an ordinary Unit density sweep")
    if (not points or solver.get("carrier_row_convergence", {}).get("mode") not in ("report", "enforce")
            or solver.get("global_continuity_closure", {}).get("mode") not in ("report", "enforce")):
        raise ValueError("Need accepted points with both continuity diagnostics enabled")

    failures = []
    absolute_only = 0
    for index, point in enumerate(points):
        status = convergence(point, solver)
        bias = float(point["bias_V"])
        closed = status["global_continuity_closure_satisfied"]
        if (not math.isfinite(bias) or not status["accepted"] or closed is None
                or status["carrier_rows_passed"] is None or None in status["global_relative_qualified"]):
            raise ValueError(f"Incomplete continuity record at index {index}")
        if not status["carrier_rows_passed"] or not closed:
            failures.append(dict(index=index, bias_V=bias, local=not status["carrier_rows_passed"],
                                 global_closure=not closed))
        elif not all(status["global_relative_qualified"]):
            absolute_only += 1

    return dict(points=len(points), failed_points=len(failures),
                local_failures=sum(r["local"] for r in failures),
                global_failures=sum(r["global_closure"] for r in failures),
                absolute_only_passes=absolute_only, first_failure=failures[0] if failures else None,
                replay_indicated=bool(failures))


def assess_stage(deck):
    cfg = json.loads(deck.read_text(encoding="utf-8"))
    sweep = cfg["sweep"]
    with (deck.parent / cfg["output_csv"]).open(newline="", encoding="utf-8") as stream:
        points = list(csv.DictReader(stream))
    result = assess(cfg["solver"], points)
    biases = [float(p["bias_V"]) for p in points]
    ascending = sweep["stop"] > sweep["start"]
    if (any(p["bias_contact"] != sweep["contact"] for p in points)
            or any(b <= a if ascending else b >= a for a, b in zip(biases, biases[1:]))
            or (sweep["stop"] == sweep["start"] and len(points) != 1)
            or not math.isclose(float(points[0]["bias_V"]), sweep["start"], rel_tol=0., abs_tol=1.e-11)
            or not math.isclose(float(points[-1]["bias_V"]), sweep["stop"], rel_tol=0., abs_tol=1.e-11)):
        raise ValueError("Expected a complete voltage sweep on the requested contact")
    return dict(contact=sweep["contact"], **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deck", type=Path)
    print(json.dumps(assess_stage(parser.parse_args().deck), indent=2, allow_nan=False))
