"""Project named Si region inputs into the classic Newton drift-diffusion solver."""
from __future__ import annotations

from math import isfinite

from ..materials.parameters import valid_regional_pair
from .coefficients import _set, v2_key
from .common import DeckEmitError


def apply_regional_physics(physics, mesh, report, solver, *, special_profile):
    selections = physics.get("region_recombination", ())
    inputs = [entry for entry in report.get("region_parameters", ()) if entry.get("regional")]
    if not selections and not inputs:
        return False
    impact = solver["impact_ionization"]
    if impact["model"] != "none" and (
            impact["model"] != "van_overstraeten" or impact.get("generation") != "current_density"
            or impact.get("current_approximation") != "density_gradient"
            or impact.get("driving_force") not in ("electric_field", "quasi_fermi_gradient")):
        raise DeckEmitError("E407", detail="regional avalanche requires Van Overstraeten with edge SG currents")
    mechanisms = solver.get("recombination", [])
    mobility = solver["mobility"]["model"]
    doping_srh = solver.get("srh_doping_dependence", {}).get("enabled", False)
    if (special_profile or any(r["material"] != "Si" for r in mesh["regions"])
            or solver.get("temperature_K") != 300 or solver.get("arithmetic_precision", "double") != "double"
            or solver.get("carrier_statistics", {}).get("model", "boltzmann") != "boltzmann"
            or solver.get("electron_quantum_potential", {}).get("enabled")
            or mobility not in ("constant", "constant_field", "masetti", "masetti_field")
            or set(mechanisms) - {"srh", "auger"}):
        raise DeckEmitError("E407", detail="regional Physics requires classical 300 K silicon, constant or Masetti "
                            "mobility and double-precision Newton without special profiles")
    rows = {r["name"]: {"name": r["name"]} for r in mesh["regions"]}
    if len(rows) != len(mesh["regions"]):
        raise DeckEmitError("E407", detail="ambiguous regional Physics mesh")
    if selections:
        if (sorted(rows) != sorted(s["name"] for s in selections)
                or set(mechanisms) != {m for s in selections for m in s["mechanisms"]}):
            raise DeckEmitError("E407", detail="regional recombination differs from mesh or effective Physics")
        for selection in selections:
            row = rows[selection["name"]]
            row["recombination"] = selection["mechanisms"]
            if "avalanche" in selection:
                if impact["model"] == "none":
                    raise DeckEmitError("E407", detail="regional avalanche requires effective Avalanche")
                row["impact_ionization"] = {"model": impact["model"] if selection["avalanche"] else "none"}
            if "mobility_model" in selection:
                row["mobility"] = {"model": selection["mobility_model"]}
            if doping_srh and not selection.get("srh_doping", True):
                row["srh_doping_dependence"] = {"enabled": False}

    # Auger.A/B/C are carrier pairs in cm^6/s. Fill missing terms from the
    # material report and evaluate the same polynomial at T/Tpar = 1.
    auger = {(p["parameter"], p["carrier"]): p["value_par"] for p in report["solver_parameters"]
             if p["material"] == "Si" and p["section"] == "Auger" and p["parameter"] in ("A", "B", "C")}
    local_auger = {}
    # Reuse the resolved carrier-specific PAR targets and the normal v2 unit
    # conversion. Regional blocks only change operands of active models.
    targets = {(p["section"], p["parameter"], p["carrier"]): v2_key(p["target"]).removeprefix("solver.")
               for p in report["solver_parameters"] if p["material"] == "Si"}
    if mobility.startswith("masetti"):
        silicon = next(m for m in report["materials"] if m["name"] == "Si")
        lattice = next((p["values"] for p in silicon["parameters"]
                        if p["section"] == "ConstantMobility" and p["parameter"] == "mumax"), None)
        if lattice:
            for carrier, value in zip(("electron", "hole"), lattice):
                solver["mobility"][carrier + "_mu_const_cm2_V_s"] = value
    for entry in inputs:
        key = entry["section"], entry["parameter"]
        for source in entry["sources"]:
            name, values = source["region"], source.get("values", [])
            if not valid_regional_pair(*key, values):
                raise DeckEmitError("E407", detail=f"invalid regional carrier pair in {name}")
            row = rows[name]
            if key[0] == "vanOverstraetendeMan":
                if row.get("impact_ionization", {}).get("model", impact["model"]) == "none":
                    continue
                if key[1] == "E0":
                    row.setdefault("impact_ionization", {})["switch_field_V_per_cm"] = values[0]
                else:
                    for carrier, value in zip(("electron", "hole"), values):
                        path = targets.get((*key, carrier), "")
                        if not path.startswith("impact_ionization."):
                            raise DeckEmitError("E407", detail=f"missing regional mapping for {key} in {name}")
                        _set(row, path, value)
                continue
            model = row.get("mobility", {}).get("model", mobility)
            local_srh = row.get("srh_doping_dependence", {}).get("enabled", doping_srh)
            if ((key[0] == "DopingDependence" and not model.startswith("masetti"))
                    or (key[0] == "HighFieldDependence" and not model.endswith("_field"))
                    or (key[0] == "Scharfetter" and key[1] != "taumax" and not local_srh and doping_srh)):
                continue
            if key == ("ConstantMobility", "mumax"):
                if model.startswith("masetti"):
                    rows[name].setdefault("mobility", {}).update(
                        electron_mu_const_cm2_V_s=values[0], hole_mu_const_cm2_V_s=values[1])
                else:
                    rows[name].update(mun_cm2_V_s=values[0], mup_cm2_V_s=values[1])
            elif key == ("Scharfetter", "taumax") and not local_srh:
                rows[name].update(tau_n_s=values[0], tau_p_s=values[1])
            elif ((key[0] == "Scharfetter" and doping_srh)
                  or (key[0] == "DopingDependence" and mobility.startswith("masetti"))
                  or (key[0] == "HighFieldDependence" and mobility.endswith("_field"))):
                for carrier, value in zip(("electron", "hole"), values):
                    path = targets.get((*key, carrier), "")
                    if not path.startswith(("mobility.", "srh_doping_dependence.")):
                        raise DeckEmitError("E407", detail=f"missing regional mapping for {key} in {name}")
                    _set(rows[name], path, value)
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
    for name, row in rows.items():
        for carrier, overrides in row.get("srh_doping_dependence", {}).items():
            if carrier == "enabled":
                continue
            lifetime = {**solver["srh_doping_dependence"][carrier], **overrides}
            if lifetime["tau_min_s"] > lifetime["tau_max_s"]:
                raise DeckEmitError("E407", detail=f"SRH minimum exceeds maximum for {carrier} in {name}")
    solver["region_physics"] = list(rows.values())
    return True
