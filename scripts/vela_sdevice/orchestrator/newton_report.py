"""Read the final Newton attempt from this runner invocation only."""
import csv
from pathlib import Path


def _last(path, match):
    last = None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if None not in row and None not in row.values() and match(row):
                last = row
    return last


def _fields(row, names):
    return {key: row[key] for key in names.split() if row.get(key)}


def attempt_summary(work: Path, stage, deck, before):
    """Keep printed operands verbatim, including extended/special values."""
    paths = history_paths(work, stage, deck)
    if not paths or before is None:
        return None
    attempts, iterations = paths
    try:
        if _stamp(attempts) == before[0]:
            return None
        attempt = _last(attempts, lambda row: bool(row.get("attempt_id")))
    except (OSError, UnicodeError, csv.Error):
        return None
    if not attempt:
        return None
    summary = _fields(attempt, "run_id segment_id attempt_id solver_method status reason retry_number "
                      "branch_acceptance_reason attempted_step_V actual_target_bias_V "
                      "initial_residual_norm final_residual_norm newton_iterations")
    try:
        if _stamp(iterations) == before[1]:
            return summary
        keys = ("run_id", "segment_id", "attempt_id")
        row = _last(iterations, lambda r: all(r.get(k) == attempt[k] for k in keys))
        if row:
            # Specialised population solvers leave some CSV columns at
            # their zero initialisers. Do not identify node zero as a culprit.
            names = "iteration event residual_norm damping line_search_attempts"
            if row.get("event") in ("potential_density", "population_bank_rose"):
                names += " raw_update_norm"
            elif row.get("event") not in ("compensated_population", "four_field_dg_newton"):
                names += (" raw_update_norm applied_update_norm top_psi_node top_psi_residual"
                          " top_phin_node top_phin_residual top_phip_node top_phip_residual")
            summary["last_iteration"] = _fields(row, names)
    except (OSError, UnicodeError, csv.Error, KeyError):
        pass
    return summary


def history_paths(work, stage, deck):
    history = deck["sweep"].get("diagnostics", {}).get("newton_history", {})
    # Leave custom sidecar files under the caller's control.
    if not history.get("enabled") or history.get("attempts_csv_file") or history.get("iterations_csv_file"):
        return ()
    stem = Path(stage["csv"]).stem
    return tuple(work / f"{stem}_newton_{kind}.csv" for kind in ("attempts", "iterations"))


def _stamp(path):
    try:
        info = path.stat()
        return info.st_ino, info.st_size, info.st_mtime_ns
    except OSError:
        return None


def history_stamp(work, stage, deck):
    return tuple(_stamp(path) for path in history_paths(work, stage, deck))
