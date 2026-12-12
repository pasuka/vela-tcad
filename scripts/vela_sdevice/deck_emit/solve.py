"""Solve-stage grouping, checkpoint interpolation and physical voltage steps."""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal, localcontext

from ..cmd_parser.syntax import SourceNumber
from .common import DeckEmitError, _decimal, _finite


def group_stages(stages, *, split_electron_initialization):
    """Group consecutive initialization solves without changing the input IR."""
    sources = deepcopy(stages)
    groups = []
    for source in sources:
        if (source["kind"] == "initial" and groups and groups[-1][-1]["kind"] == "initial"
                and not (split_electron_initialization and source["index"] in (1, 2))):
            groups[-1].append(source)
        else:
            groups.append([source])
    return groups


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
    if "list" in spec:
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
