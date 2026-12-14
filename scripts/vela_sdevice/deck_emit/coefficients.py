"""Project active PAR coefficients to Vela units, preserving source operands for extended80."""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal, localcontext

from .common import DeckEmitError, _decimal, _finite

_SUFFIXES = (
    ("_m2_V_s", "_cm2_V_s"), ("_m6_per_s", "_cm6_per_s"),
    ("_m_per_s", "_cm_per_s"), ("_m_per_V", "_cm_per_V"),
    ("_V_per_m", "_V_per_cm"), ("_m_inv", "_cm_inv"),
    ("_m_s", "_cm_s"), ("_V_m", "_V_per_cm"), ("_m3", "_cm3"), ("_m2", "_cm2"),
)
_OLD_KEYS = {"ni": "ni_cm3", "mun": "mun_cm2_V_s", "mup": "mup_cm2_V_s",
             "donors": "donors_cm3", "acceptors": "acceptors_cm3",
             "contact_radius": "contact_radius_um", "depth_m": "depth_um",
             "surface_recombination_velocity": "surface_recombination_velocity_cm_per_s"}


def v2_key(path: str) -> str:
    if path.startswith("solver.band_to_band."):
        return path
    parts = path.split(".")
    key = parts[-1]
    if key in _OLD_KEYS:
        key = _OLD_KEYS[key]
    else:
        for old, new in _SUFFIXES:
            if key.endswith(old):
                key = key[:-len(old)] + new
                break
    return ".".join(parts[:-1] + [key])


def _set(doc: dict, path: str, value: object) -> None:
    keys = path.split(".")
    for key in keys[:-1]:
        if key in doc and not isinstance(doc[key], dict):
            raise DeckEmitError("E407", detail=f"conflicting parameter path {path}")
        doc = doc.setdefault(key, {})
    doc[keys[-1]] = deepcopy(value)


def _target_value(row, value):
    path = v2_key(row["target"])
    if row["section"] == "PhuMob" and row["parameter"] == "alpha1_g_k":
        return path.removesuffix(" = -source"), -value
    return path, value


def slot_idvd_coefficients(report, temperature):
    """Resolve authoritative PAR operands in the units of the emitted deck."""
    result, auger = {}, {}
    for row in report["solver_parameters"]:
        path = v2_key(row["target"])
        literal = row.get("decimal_par")
        if literal is None or not path.startswith((
                "solver.mobility.", "solver.impact_ionization.", "solver.bandgap_narrowing.",
                "solver.srh_doping_dependence.", "solver.auger_")):
            continue
        path, value = _target_value(row, Decimal(literal))
        if row["section"] == "Auger" and row["parameter"] in ("A", "B", "C"):
            auger.setdefault((row["material"], path), {})[row["parameter"]] = value
            continue
        result[path.removeprefix("solver.")] = value
        if row["section"] == "Scharfetter" and row["parameter"] == "taumax":
            result["tau_n_s" if row["carrier"] == "electron" else "tau_p_s"] = value
    with localcontext() as context:
        context.prec = 50
        ratio = _decimal(temperature) / Decimal(300)
        for (_, path), parts in auger.items():
            result[path.removeprefix("solver.")] = parts["A"] + ratio * (parts["B"] + ratio * parts["C"])
    return {key: str(value) for key, value in result.items()}


def apply_parameters(deck, report):
    """Apply material inputs without activating new models."""
    solver = deck["solver"]
    values = {}
    for row in report["solver_parameters"]:
        if row.get("status") == "approximated" and not report.get("allow_lossy"):
            raise DeckEmitError("E407", detail="lossy materials report is not authorized")
        use_si = row["section"] == "EnormalDependence" or row["target"].startswith("solver.band_to_band.")
        field = "value_si" if use_si else "value_par"
        path, value = _target_value(row, row[field])
        if row["target"] in ("solver.auger_cn_m6_per_s", "solver.auger_cp_m6_per_s"):
            # Older reports include the raw A/B/C rows as well as the combined row.
            if row["parameter"] != "A+B(T/300)+C(T/300)^2":
                continue
            value = row["value_si"] * 1e12
        _finite(value, path)
        if path in values and values[path] != value:
            raise DeckEmitError("E407", detail=f"material-dependent {path} cannot use a global solver value")
        values[path] = value
        _set(deck, path, value)
        if row["section"] == "Scharfetter" and row["parameter"] == "taumax":
            _set(deck, "solver.tau_n_s" if row["carrier"] == "electron" else "solver.tau_p_s", value)
    # A parameter declaration does not activate a Physics option. The C++
    # schema otherwise enables doping dependence whenever this object exists.
    if "srh_doping_dependence" in solver:
        solver["srh_doping_dependence"].setdefault("enabled", False)
