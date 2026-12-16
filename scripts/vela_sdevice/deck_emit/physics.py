"""Map effective Physics declarations and material parameters to solver models."""
from __future__ import annotations

import re

from ..materials.isothermal import REFERENCE_K, lattice_mobility
from .common import DeckEmitError, _decision
from .coefficients import _set, apply_parameters
from .slot import apply_idvd_population


def _model_defaults(physics, decisions):
    deck = {"solver": {"mobility": {"model": "constant", "doping_concentration_basis": "total_impurity"}, "recombination": [],
                       "impact_ionization": {"model": "none"}}}
    solver = deck["solver"]
    # Ordinary SDevice Ohmic electrodes pin both carrier quasi-Fermi levels
    # to the applied voltage, including the minority carrier at high bias.
    solver["contact_boundary_minority_electron_relaxation"] = False
    suffixes = set()
    for model in physics["effective"]:
        if model["status"] == "unsupported":
            raise DeckEmitError(model.get("finding_id", "E106"), detail=model["key"])
        mapping = model.get("vela")
        if model["status"] != "supported" or not mapping:
            _decision(decisions, model["key"], model["parameters"], None, None, "Metadata only")
            continue
        for operation in mapping.split(";"):
            operation = operation.strip()
            match = re.fullmatch(r"(solver\.[A-Za-z0-9_.]+)(\+=|=)([^=]+)", operation)
            if not match:
                raise DeckEmitError("E407", detail=f"unsupported Physics mapping {operation}")
            path, op, raw = match.groups()
            value = {"true": True, "false": False}.get(raw, raw)
            if path == "solver.mobility.model" and op == "+=":
                suffixes.add(raw)
            elif path == "solver.recombination" and op == "+=":
                if raw not in solver["recombination"]:
                    solver["recombination"].append(raw)
            elif path == "solver.bandgap_narrowing":
                _set(deck, path + ".model", value)
            elif path == "solver.srh_doping_dependence":
                _set(deck, path + ".enabled", value)
            else:
                _set(deck, path, value)
    solver["mobility"]["model"] += "".join(s for s in ("_field", "_lombardi") if s in suffixes)
    # SDevice's Fermi correction belongs to the intrinsic-density law, not
    # to carrier-statistics selection. Explicit NoFermi overrides the default
    # without disabling Fermi populations, regardless of statement order.
    bgn = solver.get("bandgap_narrowing", {})
    if bgn.get("model") in ("old_slotboom", "bennett_wilson"):
        correction = (solver.get("carrier_statistics", {}).get("model") == "fermi_dirac")
        # Keep the qualified Boltzmann deck encoding unchanged. The C++ default
        # is false; explicit NoFermi remains explicit, including with Fermi.
        if correction:
            bgn.setdefault("fermi_statistics_correction", True)
        _decision(decisions, "EffectiveIntrinsicDensity.FermiCorrection",
                  "Fermi + OldSlotboom; explicit NoFermi overrides"
                  if bgn["model"] == "old_slotboom" else "Fermi + BennettWilson; explicit NoFermi overrides",
                  "solver.bandgap_narrowing.fermi_statistics_correction",
                  bgn.get("fermi_statistics_correction", False),
                  "SDevice intrinsic-density correction; material dEg0 remains folded in ni")
    if "_field" in suffixes:
        solver["mobility"].setdefault("high_field_driving_force", "quasi_fermi_gradient")
    if solver["impact_ionization"]["model"] != "none":
        avalanche = solver["impact_ionization"]
        avalanche.setdefault("driving_force", "quasi_fermi_gradient")
        avalanche.update(generation="current_density", current_approximation="density_gradient")
        _decision(decisions, "Avalanche", "SDevice drift-diffusion defaults",
                  "solver.impact_ionization", avalanche,
                  "Current-density source with explicit driving force; generic SG edge support")
    return deck


def silicon_lattice(report):
    silicon = next(m for m in report["materials"] if m["name"] == "Si")
    return {p["parameter"]: p["values"] for p in silicon["parameters"]
            if p["section"] == "ConstantMobility"}


def bind_masetti_lattice(solver, params):
    # The Masetti kernel reads mu_const, not the material mobility.
    if solver["mobility"]["model"].startswith("masetti") and "mumax" in params:
        n, p = lattice_mobility(params["mumax"], params.get("Exponent", [2.2, 2.2]), solver["temperature_K"])
        solver["mobility"].update(electron_mu_const_cm2_V_s=n, hole_mu_const_cm2_V_s=p)


def emit_physics(ir: dict, report: dict, decisions: list) -> dict:
    deck = _model_defaults(ir["physics"], decisions)
    apply_parameters(deck, report)
    if report.get("slot_idvd_population_coordinates"):
        apply_idvd_population(deck, report, ir["physics"]["temperature_K"] or 300, decisions)
    solver = deck["solver"]
    solver["temperature_K"] = ir["physics"]["temperature_K"]
    if report.get("temperature_K") != solver["temperature_K"]:
        raise DeckEmitError("E407", detail="IR and materials temperatures differ")
    if solver["mobility"]["model"].startswith("masetti"):
        lattice = silicon_lattice(report)
        # Only omit values already supplied by the 300 K silicon defaults
        # in MobilityModel.h. A custom mumax must also apply at T = Tref.
        if solver["temperature_K"] != REFERENCE_K or lattice.get("mumax") != [1417.0, 470.5]:
            bind_masetti_lattice(solver, lattice)
    # OldSlotboom dEg0 is already in the material ni; retain only the doping law here.
    return solver


def apply_interface_transport(solver, math_cfg, mesh, decisions):
    """Qualify the interface model before coupling it to element avalanche."""
    interface_parallel_hfs = (
        solver["mobility"].get("high_field_driving_force") == "electric_field_parallel_to_interface"
    )
    interface_reference = math_cfg.get("grad_qf_interface_hfs_reference_cm3", {})
    if interface_parallel_hfs and math_cfg.get("interface_hfs_ref_density_cm3"):
        # Metal projection also enables the STI parser. It cannot turn
        # explicit EparallelToInterface into a GradQF driving force.
        interface_reference = math_cfg["interface_hfs_ref_density_cm3"]
    if any(interface_reference.values()) and not interface_parallel_hfs:
        raise DeckEmitError("E106", detail="GradQuasiFermi interpolation to the interface electric field")
    if interface_reference:
        _decision(decisions, "RefDens_*GradQuasiFermi_EparallelToInterface",
                  interface_reference, None, None,
                  "This interpolation applies to GradQuasiFermi high-field mobility")
    if interface_parallel_hfs:
        mobility = solver["mobility"]
        if (mobility["model"] != "phumob_field_lombardi"
                or solver["temperature_K"] != 300
                or not {"Si", "SiO2"}.issubset(mesh["materials"])
                or solver.get("arithmetic_precision", "double") != "double"
                or solver.get("electron_quantum_potential", {}).get("enabled", False)):
            raise DeckEmitError("E407", detail="EparallelToInterface requires 300 K classical Si/SiO2 PhuMob/Enormal")
        mobility.update(edge_averaging="element_box_phumob",
                        high_field_gradient_discretization="element_vertex_partial_layer",
                        jacobian_field_derivatives=True,
                        surface={"discretization": "element_distance_gradient"})
        solver.setdefault("region_resolved_interface_assembly", {})["transport_edge_geometry"] = "element_box"
        avalanche = solver["impact_ionization"]
        if avalanche["model"] != "none":
            if (avalanche["model"] != "van_overstraeten"
                    or avalanche["driving_force"] != "quasi_fermi_gradient"):
                raise DeckEmitError("E407", detail="EparallelToInterface element transport supports VanOverstraeten GradQuasiFermi avalanche")
            avalanche.update(current_approximation="phumob_element_sg_best_vertex",
                             quasi_fermi_gradient_discretization="cell_gradient",
                             source_jacobian="local_ad", source_mapping_mode="element_vertex_box_measure")
        _decision(decisions, "EparallelToInterface", "nearest Si/SiO2 interface",
                  "solver.mobility.high_field_driving_force", mobility["high_field_driving_force"],
                  "Use the electric field tangent to the interface in the element mobility calculation")
    return interface_parallel_hfs
