"""Project named Si region inputs into the classic Newton drift-diffusion solver."""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
import json
from math import isfinite

from ..materials.parameters import valid_regional_pair
from ..materials.isothermal import auger_value, lattice_mobility
from ..resources import resource_root
from .coefficients import _set, v2_key
from .common import DeckEmitError
from .physics import bind_masetti_lattice, silicon_lattice


@lru_cache(maxsize=1)
def _capabilities():
    path = resource_root() / "configs/schema/regional-physics.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _check_values(group, values):
    # Use the emitted values where present. The native parser checks all
    # resolved defaults independently against this same packaged table.
    for key, allowed in _capabilities()[group].items():
        if key in values and values[key] not in allowed:
            raise DeckEmitError("E407", detail=f"regional Physics requires {group}.{key} in {allowed}")


def validate_regional_stage(solver, sweep):
    """Check the final deck, after Math and all stage-specific strategy changes."""
    def require(ok, reason):
        if not ok:
            raise DeckEmitError("E407", detail=f"regional Physics requires {reason}")

    require(solver.get("method") in ("poisson_only", "newton"), "Poisson or coupled Newton")
    temperature = solver.get("temperature_K", 300)
    require(isfinite(temperature) and temperature > 0, "a positive finite temperature")
    _check_values("transport", solver)
    precision = solver.get("arithmetic_precision", "double")
    if solver.get("state_variables") == "potential_density":
        require(precision == "double" and solver.get("primary_variable_coordinates") == "unit"
                and solver["mobility"]["model"] == "constant"
                and solver["impact_ionization"]["model"] == "none",
                "double Unit population coordinates with constant mobility and no avalanche")
    require(precision == "double" or (
        precision == "extended80" and solver.get("require_end_to_end_precision") is False
        and "extended80_stage_profile" not in solver),
        "double precision or explicit --allow-mixed-extended80 without a specialized profile")
    require(solver.get("carrier_statistics", {}).get("model", "boltzmann") == "boltzmann",
            "Boltzmann statistics")
    require(not solver.get("electron_quantum_potential", {}).get("enabled"), "classical transport")
    require(solver["mobility"]["model"] in ("constant", "constant_field", "masetti", "masetti_field"),
            "constant or Masetti mobility")
    require(not set(solver.get("recombination", [])) - {"srh", "auger"}
            and solver.get("band_to_band", {}).get("model", "none") == "none",
            "SRH/Auger without tunneling")
    impact = solver["impact_ionization"]
    tracing = sweep.get("diagnostics", {}).get("path_ionization_integrals", {}).get("enabled")
    if impact["model"] == "none":
        require(not tracing, "active avalanche for ionization integrals")
        return
    require(all(key in impact for key in ("generation", "current_approximation", "driving_force")),
            "explicit avalanche generation, current and driving force")
    require(impact.get("temperature_K", temperature) == temperature, "one avalanche temperature")
    _check_values("impact_ionization", impact)


def effective_region(solver, row):
    """Project inherited solver values for diagnostics without mutating the sparse deck."""
    def overlay(base, local):
        result = deepcopy(base)
        for key, value in local.items():
            result[key] = overlay(result.get(key, {}), value) if isinstance(value, dict) else deepcopy(value)
        return result

    fields = ("temperature_K", "mobility", "mun_cm2_V_s", "mup_cm2_V_s", "recombination",
              "srh_doping_dependence", "tau_n_s", "tau_p_s", "auger_cn_cm6_per_s",
              "auger_cp_cm6_per_s", "impact_ionization", "carrier_statistics", "bandgap_narrowing")
    result = overlay({k: solver[k] for k in fields if k in solver}, row)
    mobility = result["mobility"]
    doped = mobility["model"].startswith("masetti")
    high_field = mobility["model"].endswith("_field")
    for key in list(mobility):
        if key.startswith(("electron_", "hole_")):
            saturation = key.endswith(("_saturation_velocity_cm_s", "_field_beta"))
            if not (high_field if saturation else doped):
                del mobility[key]
    if not high_field:
        mobility.pop("high_field_driving_force", None)
    if doped:
        result.pop("mun_cm2_V_s", None)
        result.pop("mup_cm2_V_s", None)
    if result["impact_ionization"]["model"] == "none":
        result["impact_ionization"] = {"model": "none"}
    if "srh" not in result.get("recombination", ()):
        for key in ("tau_n_s", "tau_p_s", "srh_doping_dependence"):
            result.pop(key, None)
    elif not result.get("srh_doping_dependence", {}).get("enabled"):
        law = result.pop("srh_doping_dependence", {})
        if law.get("temperature_dependence"):
            result["srh_doping_dependence"] = {k: v for k, v in law.items() if k not in ("electron", "hole")}
    else:
        result.pop("tau_n_s", None)
        result.pop("tau_p_s", None)
    if "auger" not in result.get("recombination", ()):
        for key in ("auger_cn_cm6_per_s", "auger_cp_cm6_per_s"):
            result.pop(key, None)
    return result


def regional_report(physics, report, solver, bindings):
    """Keep PAR operands distinct from the activated laws and converted solver values."""
    sources = {(s["region"], p["section"], p["parameter"]): s
               for p in report.get("region_parameters", ()) for s in p["sources"]}
    result = []
    for row in sorted(solver["region_physics"], key=lambda r: r["name"]):
        name = row["name"]
        operands = []
        for p in report.get("solver_parameters", ()):
            if p["material"] != "Si":
                continue
            source = sources.get((name, p["section"], p["parameter"]), p)
            values = source.get("values")
            value = p.get("value_par")
            if values and p.get("carrier") in ("electron", "hole"):
                value = values[int(p["carrier"] == "hole")]
            operands.append(dict(section=p["section"], parameter=p["parameter"], carrier=p.get("carrier"),
                                 value=value, unit=p.get("unit_par"), origin=source.get("origin"),
                                 source=source.get("source")))
        result.append(dict(name=name, material="Si", effective=effective_region(solver, row),
                           global_models=physics.get("global", []),
                           scopes=[b for b in bindings if name in b["regions"]], par_inputs=operands))
    return result


def apply_regional_physics(physics, mesh, report, solver, *, special_profile):
    selections = physics.get("region_recombination", ())
    inputs = [entry for entry in report.get("region_parameters", ()) if entry.get("regional")]
    if not selections and not inputs:
        return False
    impact = solver["impact_ionization"]
    mechanisms = solver.get("recombination", [])
    mobility = solver["mobility"]["model"]
    doping_srh = solver.get("srh_doping_dependence", {}).get("enabled", False)
    if special_profile or any(r["material"] != "Si" for r in mesh["regions"]):
        raise DeckEmitError("E407", detail="regional Physics requires silicon without special profiles")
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
    # material report and use the same temperature law as the global coefficients.
    temperature = solver["temperature_K"]
    auger = {(p["parameter"], p["carrier"]): p["value_par"] for p in report["solver_parameters"]
             if p["material"] == "Si" and p["section"] == "Auger" and p["parameter"] in ("A", "B", "C")}
    local_auger = {}
    # Reuse the resolved carrier-specific PAR targets and the normal v2 unit
    # conversion. Regional blocks only change operands of active models.
    targets = {(p["section"], p["parameter"], p["carrier"]): v2_key(p["target"]).removeprefix("solver.")
               for p in report["solver_parameters"] if p["material"] == "Si"}
    lattice_params = silicon_lattice(report)
    bind_masetti_lattice(solver, lattice_params)
    local_lattice = {}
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
            if key[0] == "ConstantMobility":
                local_lattice.setdefault(name, lattice_params.copy())[key[1]] = values
                continue
            if key == ("Scharfetter", "Talpha"):
                if not solver.get("srh_doping_dependence", {}).get("temperature_dependence"):
                    raise DeckEmitError("E407", detail="regional Talpha requires SRH(TempDependence)")
                row.setdefault("srh_doping_dependence", {}).update(
                    electron_temperature_exponent=values[0], hole_temperature_exponent=values[1])
                continue
            model = row.get("mobility", {}).get("model", mobility)
            local_srh = row.get("srh_doping_dependence", {}).get("enabled", doping_srh)
            if ((key[0] == "DopingDependence" and not model.startswith("masetti"))
                    or (key[0] == "HighFieldDependence" and not model.endswith("_field"))
                    or (key[0] == "Scharfetter" and key[1] != "taumax" and not local_srh and doping_srh)):
                continue
            if key == ("Scharfetter", "taumax") and not local_srh:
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
    for name, params in local_lattice.items():
        try:
            n, p = lattice_mobility(params["mumax"], params.get("Exponent", [2.2, 2.2]), temperature)
        except ValueError as exc:
            raise DeckEmitError("E407", detail=f"invalid mobility in {name}: {exc}") from exc
        row = rows[name]
        if row.get("mobility", {}).get("model", mobility).startswith("masetti"):
            row.setdefault("mobility", {}).update(electron_mu_const_cm2_V_s=n, hole_mu_const_cm2_V_s=p)
        else:
            row.update(mun_cm2_V_s=n, mup_cm2_V_s=p)
    for name, terms in local_auger.items():
        for carrier, suffix in (("electron", "n"), ("hole", "p")):
            value = auger_value(*(terms[k, carrier] for k in "ABC"), temperature)
            if not isfinite(value) or value < 0:
                raise DeckEmitError("E407", detail=f"invalid effective Auger coefficient in {name}")
            rows[name][f"auger_c{suffix}_cm6_per_s"] = value
    for name, row in rows.items():
        for carrier, overrides in row.get("srh_doping_dependence", {}).items():
            if carrier not in ("electron", "hole"):
                continue
            lifetime = {**solver["srh_doping_dependence"][carrier], **overrides}
            if lifetime["tau_min_s"] > lifetime["tau_max_s"]:
                raise DeckEmitError("E407", detail=f"SRH minimum exceeds maximum for {carrier} in {name}")
    solver["region_physics"] = list(rows.values())
    return True
