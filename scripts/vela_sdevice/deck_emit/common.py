"""Deck diagnostics and precision-preserving scalar conversions."""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass
from decimal import Decimal
import math

from ..cmd_parser.syntax import SourceNumber

_MESSAGES = {
    "E401": "Electrode '{name}' has no matching contact in the mesh (contacts: {list})",
    "E406": "Generated deck '{deck}' fails schema validation: {detail}",
    "E407": "Stage chain is inconsistent: {detail}",
    "E408": "Node-volume policy '{policy}' requires a non-obtuse mesh ({n} obtuse elements)",
    "E409": "Sidecar '{file}' is invalid: {detail}",
}


class DeckEmitError(ValueError):
    def __init__(self, message_id: str, **fields: object) -> None:
        self.message_id = message_id
        self.fields = fields
        self.message = _MESSAGES.get(message_id, "{detail}").format(
            **{"detail": message_id, **fields})
        super().__init__(f"{message_id}: {self.message}")


def _finite(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value):
        raise DeckEmitError("E407", detail=f"{label} must be a finite number")
    return value if isinstance(value, SourceNumber) else float(value)


def _decimal(value: float) -> Decimal:
    if isinstance(value, SourceNumber):
        return Decimal(value.literal)
    if isinstance(value, int):
        return Decimal(value)
    return Decimal.from_float(value)


def _decision(decisions: list, keyword: str, value: object, key: str | None,
              mapped: object, note: str, message_id: str | None = None,
              stage: int | None = None) -> None:
    entry = {"keyword": keyword, "value": deepcopy(value), "vela_key": key,
             "vela_value": deepcopy(mapped), "note": note}
    if message_id:
        entry["message_id"] = message_id
    if stage is not None:
        entry["stage"] = stage
    decisions.append(entry)


@dataclass(frozen=True)
class StageControls:
    """Inputs for one stage, in effect before any profile overrides.

    The deck, plan entry and decisions are shared output objects. Keep the
    original CMD equation set and method available after a solver override.
    """
    deck: dict
    entry: dict
    decisions: list
    math_cfg: dict
    kind: str
    method: str
    cmd_iterations: int
    line_damping: float
    not_damped: int

    @property
    def index(self) -> int:
        return self.entry["index"]
