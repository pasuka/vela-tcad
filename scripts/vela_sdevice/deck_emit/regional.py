"""Project named Si region inputs into the classic Newton drift-diffusion solver."""
from __future__ import annotations

from math import isfinite

from .common import DeckEmitError


def apply_regional_physics(physics, mesh, report, solver, *, special_profile):
    selections = physics.get("region_recombination", ())
    inputs = [entry for entry in report.get("region_parameters", ()) if entry.get("regional")]
    if not selections and not inputs:
        return False
    mechanisms = solver.get("recombination", [])
    if (special_profile or any(r["material"] != "Si" for r in mesh["regions"])
            or solver.get("temperature_K") != 300 or solver.get("arithmetic_precision", "double") != "double"
            or solver.get("carrier_statistics", {}).get("model", "boltzmann") != "boltzmann"
            or solver.get("electron_quantum_potential", {}).get("enabled")
            or solver["mobility"]["model"] != "constant" or solver["impact_ionization"]["model"] != "none"
            or solver.get("srh_doping_dependence", {}).get("enabled")
            or set(mechanisms) - {"srh", "auger"}):
        raise DeckEmitError("E407", detail="regional Physics requires classical 300 K silicon, constant "
                            "mobility and double-precision Newton without special profiles")
    rows = {r["name"]: {"name": r["name"]} for r in mesh["regions"]}
    if len(rows) != len(mesh["regions"]):
        raise DeckEmitError("E407", detail="ambiguous regional Physics mesh")
    if selections:
        if (sorted(rows) != sorted(s["name"] for s in selections)
                or set(mechanisms) != {m for s in selections for m in s["mechanisms"]}):
            raise DeckEmitError("E407", detail="regional recombination differs from mesh or effective Physics")
        for selection in selections:
            rows[selection["name"]]["recombination"] = selection["mechanisms"]

    # Auger.A/B/C are carrier pairs in cm^6/s. Fill missing terms from the
    # material report and evaluate the same polynomial at T/Tpar = 1.
    auger = {(p["parameter"], p["carrier"]): p["value_par"] for p in report["solver_parameters"]
             if p["material"] == "Si" and p["section"] == "Auger" and p["parameter"] in ("A", "B", "C")}
    local_auger = {}
    pairs = {("ConstantMobility", "mumax"): ("mun_cm2_V_s", "mup_cm2_V_s"),
             ("Scharfetter", "taumax"): ("tau_n_s", "tau_p_s")}
    for entry in inputs:
        key = entry["section"], entry["parameter"]
        for source in entry["sources"]:
            name, values = source["region"], source.get("values", [])
            if len(values) != 2 or not all(isfinite(x) for x in values):
                raise DeckEmitError("E407", detail=f"invalid regional carrier pair in {name}")
            if key in pairs and min(values) > 0:
                rows[name].update(zip(pairs[key], values))
            elif key[0] == "Auger" and key[1] in ("A", "B", "C") and len(auger) == 6:
                terms = local_auger.setdefault(name, auger.copy())
                for carrier, value in zip(("electron", "hole"), values):
                    terms[key[1], carrier] = value
            else:
                raise DeckEmitError("E407", detail=f"invalid regional parameter {key} in {name}")
    for name, terms in local_auger.items():
        for carrier, suffix in (("electron", "n"), ("hole", "p")):
            value = sum(terms[k, carrier] for k in ("A", "B", "C"))
            if not isfinite(value) or value < 0:
                raise DeckEmitError("E407", detail=f"invalid effective Auger coefficient in {name}")
            rows[name][f"auger_c{suffix}_cm6_per_s"] = value
    solver["region_physics"] = list(rows.values())
    return True
