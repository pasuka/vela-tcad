"""Map effective Physics declarations and material parameters to solver models."""
from __future__ import annotations

from copy import deepcopy
from decimal import Decimal, localcontext
import re

from ..cmd_parser.syntax import SourceNumber
from .common import DeckEmitError, _decimal, _decision, _finite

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


def _slot_idvd_coefficients(report, temperature):
    """Resolve authoritative PAR operands in the units of the emitted deck."""
    result, auger = {}, {}
    for row in report["solver_parameters"]:
        path = v2_key(row["target"])
        literal = row.get("decimal_par")
        if literal is None or not path.startswith((
                "solver.mobility.", "solver.impact_ionization.", "solver.bandgap_narrowing.",
                "solver.srh_doping_dependence.", "solver.auger_")):
            continue
        value = Decimal(literal)
        if row["section"] == "PhuMob" and row["parameter"] == "alpha1_g_k":
            path = path.removesuffix(" = -source")
            value = -value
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


def emit_physics(ir: dict, report: dict, decisions: list) -> dict:
    deck = {"solver": {"mobility": {"model": "constant", "doping_concentration_basis": "total_impurity"}, "recombination": [],
                       "impact_ionization": {"model": "none"}}}
    solver = deck["solver"]
    # Ordinary SDevice Ohmic electrodes pin both carrier quasi-Fermi levels
    # to the applied voltage, including the minority carrier at high bias.
    solver["contact_boundary_minority_electron_relaxation"] = False
    suffixes = set()
    for model in ir["physics"]["effective"]:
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
    values = {}
    for row in report["solver_parameters"]:
        if row.get("status") == "approximated" and not report.get("allow_lossy"):
            raise DeckEmitError("E407", detail="lossy materials report is not authorized")
        path = v2_key(row["target"])
        value = row["value_si"] if path.startswith("solver.band_to_band.") else row["value_par"]
        if row["section"] == "PhuMob" and row["parameter"] == "alpha1_g_k":
            path = path.removesuffix(" = -source")
            value = -value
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
    if report.get("slot_idvd_population_coordinates"):
        solver["state_variables"] = "potential_density"
        solver["coupled_operator"] = "legacy"
        solver["primary_variable_coordinates"] = "physical"
        solver["carrier_statistics"].update(model="fermi_dirac_joyce_dixon", transport="effective_band_sg")
        solver["normalization"] = {"reference_concentration_cm3": "auto"}
        solver["auger_excess_product"] = "generalized_fermi"
        solver["recombination_materials"] = ["Si"]
        solver["recombination_volume_policy"] = "material_local_box"
        solver["population_stopping_rule"] = "native_approx"
        solver["population_update"] = {"protection": "local_nonpositive"}
        solver["contact_preprojection"] = True
        solver["contact_boundary_reconstruction"] = "legacy_node_local"
        _decision(decisions, "SLOT IdVd Ohmic contacts", "local signed doping",
                  "solver.contact_boundary_reconstruction", "legacy_node_local",
                  "Preserve the local doping polarity on mixed source/body and gate contacts")
        for key, literal in _slot_idvd_coefficients(report, ir["physics"]["temperature_K"] or 300).items():
            _set(deck, "solver." + key, SourceNumber(literal))
        _decision(decisions, "Fermi", True, "solver.carrier_statistics.model",
                  "fermi_dirac_joyce_dixon", "Use the verified SLOT Fermi approximation")
        _decision(decisions, "SLOT IdVd", "ExtendedPrecision with Fermi and PhuMob",
                  "solver.state_variables", "potential_density",
                  "Use Unit-scaled populations and effective-band SG")
    solver["temperature_K"] = ir["physics"]["temperature_K"] or 300.0
    if report.get("temperature_K") != solver["temperature_K"]:
        raise DeckEmitError("E407", detail="IR and materials temperatures differ")
    # OldSlotboom dEg0 is already in the material ni; retain only the doping law here.
    return solver



def apply_interface_transport(solver, math_cfg, mesh, decisions):
    """Qualify the interface model before coupling it to element avalanche."""
    interface_parallel_hfs = (
        solver["mobility"].get("high_field_driving_force") == "electric_field_parallel_to_interface"
    )
    interface_reference = math_cfg.get("grad_qf_interface_hfs_reference_cm3", {})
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
