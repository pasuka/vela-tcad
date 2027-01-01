"""One-way replay policy for classical voltage-controlled density stages."""

import csv
import io
import math

from .deck_emit.profiles import continuity_gates


def prepare(decks):
    """Enable diagnostics without weakening an existing strict solve."""
    if not decks:
        raise ValueError("Adaptive population requires a density stage")
    previous = None
    for index, deck in enumerate(decks):
        s, sweep = deck["solver"], deck["sweep"]
        if (s.get("state_variables") != "potential_density"
                or s.get("primary_variable_coordinates") != "unit"
                or s.get("method") != "newton"
                or s.get("coupled_operator", "legacy") != "legacy"
                or s.get("arithmetic_precision", "double") != "double"
                or s.get("compensated_population_state")
                or s.get("poisson_electron_initialization")
                or s.get("electron_quantum_potential", {}).get("enabled")
                or s.get("impact_ionization", {}).get("model", "none") != "none"
                or s.get("population_writeback", "independent") != "independent"
                or s.get("mobility", {}).get("model") not in
                ("constant", "masetti", "masetti_field", "phumob", "phumob_lombardi",
                 "phumob_field_lombardi")):
            raise ValueError(f"Stage {index} needs ordinary classical double legacy Unit density Newton")
        if (sweep.get("mode", "iv") != "iv"
                or any(k in sweep for k in ("external_circuit", "fixed_contact_current",
                                            "voltage_to_current", "voltage_goals", "frozen_state_compute_current"))
                or "arclength" in sweep.get("continuation", {})
                or sweep.get("initial_state_file") != previous
                or not sweep.get("write_state_file")):
            raise ValueError("Adaptive population requires a fresh, contiguous voltage sweep")
        previous = sweep["write_state_file"]
        for name, defaults in continuity_gates(s["max_iter"], "report").items():
            gate = s.setdefault(name, {})
            if gate.get("mode", "off") not in ("off", "report"):
                raise ValueError(f"Adaptive population cannot replace an enforced {name}")
            # Use the same physical thresholds at 0 V as on a warm voltage ramp.
            # Explicit tolerances, including zero source cutoffs, take precedence.
            for key, value in defaults.items():
                gate.setdefault(key, value)
            gate["mode"] = "report"


def promote(decks):
    """Restart from initialization, preserving physical models and gate thresholds."""
    for deck in decks:
        solver = deck["solver"]
        solver["compensated_population_state"] = True
        for ordinary in ("population_stopping_rule", "population_linear_defect"):
            solver.pop(ordinary, None)
        for name in ("carrier_row_convergence", "global_continuity_closure"):
            solver[name]["mode"] = "enforce"


def _residuals(row):
    bias = float(row["bias_V"])
    norms = [float(row[f"final_{b}_residual_norm"])
             for b in ("psi", "electron_continuity", "hole_continuity")]
    if not math.isfinite(bias) or any(not math.isfinite(v) or v < 0 for v in norms):
        raise ValueError("Invalid density residuals")
    return bias, norms


def first_failure(records):
    """Inspect accepted rows, even if an earlier row already requested replay."""
    first = None
    for i, row in enumerate(records):
        try:
            violations = int(row["carrier_row_violations"])
            closure = row["global_continuity_closure_satisfied"]
            bias, norms = _residuals(row)
            if violations < 0 or closure not in ("0", "1", "false", "true"):
                raise ValueError
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"Missing or invalid density diagnostics at point {i}") from error
        failed = closure in ("0", "false")
        if first is None and (violations or failed):
            first = dict(point=i, bias_V=bias, carrier_row_violations=violations,
                         global_failure=failed, block_norms=norms)
    return first


def completed_rows(path):
    """After runner exit a partial record must not disappear from the audit."""
    text = path.read_text(encoding="utf-8-sig")
    if not text.endswith("\n"):
        raise ValueError("Incomplete density CSV")
    reader = csv.DictReader(io.StringIO(text), strict=True)
    try:
        rows = list(reader)
    except csv.Error as error:
        raise ValueError("Invalid density CSV") from error
    if (not rows or len(set(reader.fieldnames)) != len(reader.fieldnames)
            or any(None in r or None in r.values() or r.get("converged") not in
                   ("0", "1", "true", "false") for r in rows)):
        raise ValueError("Malformed density CSV")
    return rows


def accepted_rows(path):
    rows = completed_rows(path)
    if rows[-1]["converged"] not in ("1", "true"):
        raise ValueError("Successful stage ended with a rejected density point")
    return [r for r in rows if r["converged"] in ("1", "true")]


def newton_failure(path, accepted_count):
    """Recognize only a complete, terminal numerical rejection from a failed runner."""
    if not path.is_file():
        return None
    try:
        rows = completed_rows(path)
        if sum(r["converged"] in ("1", "true") for r in rows) != accepted_count:
            return None
        row = rows[-1]
        reason = row["failure_reason"].partition(";")[0]
        if (row["converged"] not in ("0", "false") or reason not in
                ("coupled line search rejected update", "coupled Newton iteration budget exhausted")):
            return None
        bias, norms = _residuals(row)
        iterations = int(row["iterations"])
        if iterations <= 0:
            return None
    except (KeyError, TypeError, ValueError):
        return None
    return dict(reason=reason, csv_row=len(rows) - 1, accepted_points=accepted_count,
                bias_V=bias, iterations=iterations, block_norms=norms)
