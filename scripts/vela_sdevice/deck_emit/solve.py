"""Solve-stage grouping, checkpoint interpolation and physical voltage steps."""
from __future__ import annotations

from decimal import Decimal, localcontext

from ..cmd_parser.syntax import SourceNumber
from .common import DeckEmitError, _decimal, _finite


def voltage_ramp(source, start, *, supported):
    """Choose a moving coordinate, then parameterize all other goals by its t."""
    first = source.get("goal")
    additional = source.get("additional_goals")
    if not additional:
        return first, []
    if not supported or source.get("current_mode_contacts"):
        raise DeckEmitError("E407", detail="Simultaneous goals need a double-precision voltage sweep "
                            "without current, resistor or bound device controls")
    endpoints = {}
    for goal in [first, *additional]:
        name = goal["contact"]
        if name not in start or name in endpoints or "voltage_V" not in goal or "current_A_per_um" in goal:
            raise DeckEmitError("E407", detail=f"Expected distinct voltage goals on declared contacts: {name}")
        endpoints[name] = _finite(goal["voltage_V"], "Goal")
    # A constant first goal must not turn the entire sweep into equilibrium.
    primary = next((name for name, value in endpoints.items() if value != start[name]), None)
    if primary is None:
        return first, []
    companions = [{"contact": name, "start_V": start[name], "stop_V": value}
                  for name, value in endpoints.items() if name != primary]
    return {"contact": primary, "voltage_V": endpoints[primary]}, companions


def step_controls(control, *, wide):
    """Resolve omitted normalized steps inside the requested interval."""
    values = {key: control[key] if control[key] is not None else SourceNumber(default)
              for key, default in (("initial_step", ".1"), ("min_step", ".001"),
                                   ("max_step", "1"), ("increment", "2"), ("decrement", "2"))}
    number = _decimal if wide else float
    if control["initial_step"] is None:
        values["initial_step"] = min(values["initial_step"], values["max_step"], key=number)
        if control["min_step"] is not None:
            values["initial_step"] = max(values["initial_step"], values["min_step"], key=number)
    if control["min_step"] is None:
        values["min_step"] = min(values["min_step"], values["initial_step"], key=number)
    limits = {key: number(_finite(value, key)) for key, value in values.items()}
    if (not 0 < limits["min_step"] <= limits["initial_step"] <= limits["max_step"] <= 1
            or limits["increment"] < 1 or limits["decrement"] <= 1):
        raise DeckEmitError("E407", detail="invalid Quasistationary step controls")
    return values


def _voltage_steps(v0, v1, controls, intervals, wide):
    # The runner's nominal step adds regular mandatory landings. In a CMD
    # ramp, MaxStep limits adaptive trials and only a full-range interval
    # request defines a regular landing grid.
    if not wide:
        span = v1 - v0
        delta = abs(span)
        return (span / intervals if intervals else span,
                *(delta * controls[key] for key in ("initial_step", "min_step", "max_step")),
                1.0 / controls["decrement"])
    with localcontext() as context:
        context.prec = 80
        span = _decimal(v1) - _decimal(v0)
        nominal = span / intervals if intervals else span
        absolute = [abs(span) * _decimal(controls[key]) for key in ("initial_step", "min_step", "max_step")]
        return tuple(SourceNumber(str(value)) for value in (
            nominal, *absolute, Decimal(1) / _decimal(controls["decrement"])))


def _ordered_times(values, wide):
    if wide:
        unique = {_decimal(_finite(value, "Time")): value for value in values}
        return [unique[key] for key in sorted(unique)]
    return sorted(set(_finite(value, "Time") for value in values))


def expand_times(spec: dict | None, *, wide: bool = False) -> list[float]:
    """Expand a C1 Time list/range with exact declared endpoints."""
    if spec is None:
        return []
    if "ranges" in spec:
        values = [t for part in spec["ranges"] for t in expand_times(part, wide=wide)]
    elif "list" in spec:
        values = spec["list"]
    else:
        a, b = spec["range"]
        count = spec["intervals"]
        start, end = (_decimal(a), _decimal(b)) if wide else (a, b)
        if isinstance(count, bool) or not isinstance(count, int) or count < 1 or start > end:
            raise DeckEmitError("E407", detail="invalid Time range or interval count")
        with localcontext() as context:
            context.prec = 80
            interior = [start + (end - start) * i / count for i in range(1, count)]
        values = [a, *(SourceNumber(str(value)) for value in interior), b] if wide else [a, *interior, b]
    result = _ordered_times(values, wide)
    if not result or (wide and (_decimal(result[0]) < 0 or _decimal(result[-1]) > 1)) or (
            not wide and (result[0] < 0 or result[-1] > 1)):
        raise DeckEmitError("E407", detail="Time points must lie in [0,1]")
    return result


def _bias(v0: float, v1: float, t: float, *, wide: bool = False) -> float:
    if wide:
        with localcontext() as context:
            context.prec = 80
            start, end, position = _decimal(v0), _decimal(v1), _decimal(t)
            if position == 0:
                return v0
            if position == 1:
                return v1
            return SourceNumber(str(start + position * (end - start)))
    return v0 if t == 0 else v1 if t == 1 else v0 + t * (v1 - v0)
