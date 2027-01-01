"""Apply qualified operator profiles in the order selected by the emitter."""
from __future__ import annotations

from copy import deepcopy

from .common import DeckEmitError, StageControls, _decision
from .strategies import BIPOLAR, supports_two_terminal_population
from ..transport_controls import population_metric

from ..avalanche_profiles import BV_CONFIGURATION_PROFILES

AVALANCHE_PROFILES = deepcopy(BV_CONFIGURATION_PROFILES)
PN2D_OBTUSE_PROFILE = "element_edge_sg_gss_laux_qualified_obtuse"
AVALANCHE_PROFILES[PN2D_OBTUSE_PROFILE] = {
    "impact_ionization": AVALANCHE_PROFILES["element_edge_sg_gss_laux"]["impact_ionization"],
    "mesh_geometry": {"node_volume_policy": "mixed_voronoi", "require_non_obtuse": False,
                      "edge_coupling_policy": "assembled_delaunay_fallback"},
}


def _apply_avalanche_profile(deck, profile, math_cfg):
    bundle = AVALANCHE_PROFILES[profile]
    deck["solver"]["impact_ionization"].update(
        bundle["impact_ionization"], quasi_fermi_gradient_discretization="cell_gradient",
        contact_electric_field_fallback=True,
        source_jacobian="local_ad" if math_cfg["aval_derivatives"] else "frozen")
    deck["mesh_geometry"].update(bundle["mesh_geometry"])
    return bundle


def _merge(dst: dict, src: dict, prefix: str, overridden: list, decisions: list, index: int) -> None:
    for key, value in src.items():
        path = f"{prefix}.{key}" if prefix else key
        if isinstance(value, dict):
            if not isinstance(dst.get(key), dict):
                dst[key] = {}
            _merge(dst[key], value, path, overridden, decisions, index)
        else:
            dst[key] = deepcopy(value)
            overridden.append(path)
            _decision(decisions, "sidecar", value, path, value, "Sidecar override", "W207", index)


def continuity_gates(max_iter, mode="enforce"):
    """Source-aware thresholds shared by continuation and adaptive initialization."""
    return {
        "carrier_row_convergence": dict(mode=mode, eps_row=0.001, scale_floor=1e-30,
                                        min_source_scale_fraction=0.0, min_source_scale=1e-18,
                                        min_newton_max_iter=max_iter),
        "global_continuity_closure": dict(mode=mode, tolerance=0.01, source_floor=1e-14),
    }


def apply_voltage_profile(stage: StageControls, *, split_electron_initialization,
                          population_strategy, igbt_voltage_stage, igbt_breakdown,
                          bank_rose_threshold):
    sweep = stage.deck["sweep"]
    if split_electron_initialization and stage.kind == "load":
        stage.deck["solver"].update(state_variables="potential_density", primary_variable_coordinates="unit")
    if (population_strategy or igbt_voltage_stage) and stage.method != "poisson_only":
        update = population_metric(stage.math_cfg)
        stage_solver = stage.deck["solver"]
        stage_solver.update(method="newton", warm_start=True, state_variables="potential_density",
                            primary_variable_coordinates="unit", quasi_fermi_reference="none",
                            quasi_fermi_update_limit_V=0.0, line_search=False,
                            population_stopping_rule="native_approx", population_update_convergence=update)
        if igbt_voltage_stage:
            stage_solver["population_linear_defect"] = "eft"
        stage_solver.setdefault("continuity_row_scaling", {})["enabled"] = False
        stage_solver.setdefault("carrier_row_convergence", {})["mode"] = "report"
        stage_solver.setdefault("global_continuity_closure", {}).update(
            mode="report", tolerance=0.01, source_floor=1e-14)
        if population_strategy == BIPOLAR:
            stage_solver["auger_excess_product"] = "classical_np"
        _decision(stage.decisions, "Voltage sweep", population_strategy or "classical Si/SiO2 MOS voltage stage",
                  "solver.population_update_convergence", update,
                  "Use the CMD update metric and Unit population coordinates for coupled Newton", stage=stage.index)
    if igbt_voltage_stage:
        if stage.method != "poisson_only" and stage.not_damped < stage.cmd_iterations:
            bank_rose_threshold = stage.not_damped
        if bank_rose_threshold is None:
            line_search = stage.line_damping < 1.0
            stage.deck["solver"]["line_search"] = line_search
            note = ("Use Vela merit backtracking for the requested damping; "
                    "the Sentaurus minimum damping factor is not reproduced"
                    if line_search else "Use full Newton updates for this CMD stage")
            _decision(stage.decisions, "LineSearchDamping/NotDamped", [stage.line_damping, stage.not_damped],
                      "solver.line_search", line_search, note, "W201" if line_search else None, stage.index)
    if igbt_breakdown and "external_circuit" in sweep:
        circuit = sweep["external_circuit"]
        circuit.update(solver="coupled_newton", max_iterations=stage.cmd_iterations,
                       coupled_linear_solver="direct_bordered",
                       coupled_preserve_contact_potential=True,
                       coupled_step_control="quasistationary",
                       coupled_line_search_mode="merit" if stage.deck["solver"]["line_search"] else "full_step",
                       physical_acceptance_mode="report", load_line_convergence_mode="report",
                       coupled_update_convergence=dict(stage.deck["solver"]["population_update_convergence"],
                                                       mode="report"))
        sweep["doping_well_current"] = True
        _decision(stage.decisions, "Resist", circuit["resistance_ohm_um"], "sweep.external_circuit", circuit,
                  "Use coupled collector load-line Newton for the isothermal IGBT breakdown", stage=stage.index)
    return bank_rose_threshold


def apply_sidecar(stage: StageControls, sidecar, reserved_sidecar_keys, stage_reltol):
    sweep = stage.deck["sweep"]
    overrides = {key: deepcopy(value) for key, value in sidecar.items()
                 if key not in reserved_sidecar_keys}
    if stage_reltol is not None:
        overrides.setdefault("solver", {})["reltol"] = stage_reltol
    if "sweep" in overrides:
        for key in ("external_circuit", "voltage_to_current"):
            if key not in sweep:
                overrides["sweep"].pop(key, None)
    _merge(stage.deck, overrides,
           "", stage.entry["sidecar_overrides"], stage.decisions, stage.index)
    circuit = sweep.get("external_circuit")
    default_circuit_solver = ("coupled_newton" if sidecar.get("bvmethods_operator_profile")
                              else "nested_scalar")
    if circuit and circuit.get("solver", default_circuit_solver) == "coupled_newton":
        if "max_iterations" not in circuit:
            circuit["max_iterations"] = stage.cmd_iterations
            _decision(stage.decisions, "Iterations", stage.cmd_iterations,
                      "sweep.external_circuit.max_iterations", stage.cmd_iterations,
                      "Use the effective CMD budget for coupled Newton and adaptive stepping",
                      stage=stage.index)
    if gradient := sidecar.get("high_field_gradient_discretization"):
        mobility = stage.deck["solver"]["mobility"]
        if "_field" not in mobility["model"] or mobility.get("high_field_driving_force") != "quasi_fermi_gradient":
            raise DeckEmitError("E409", file="sidecar", detail="gradient recovery requires active high-field GradQF mobility")
        if gradient in ("electron_box_partial_layer", "box_partial_layer") and (
            mobility["model"] != "constant_field"
            or mobility.get("edge_averaging", "auto") not in ("auto", "legacy")
            or mobility.get("carrier_current_discretization", "scharfetter_gummel_edge") != "scharfetter_gummel_edge"
            or stage.deck["mesh_geometry"].get("poisson_permittivity_policy") != "cell_material"
        ):
            raise DeckEmitError("E409", file="sidecar", detail=(
                f"{gradient} requires constant_field, default edge SG averaging and cell_material geometry"))
        mobility["high_field_gradient_discretization"] = gradient
        key = "solver.mobility.high_field_gradient_discretization"
        stage.entry["sidecar_overrides"].append(key)
        _decision(stage.decisions, "high_field_gradient_discretization", gradient,
                  key, gradient, "Explicit numerical gradient recovery; mobility law and coefficients unchanged", "W207", stage.index)
    if profile := sidecar.get("avalanche_current_support_profile"):
        avalanche = stage.deck["solver"]["impact_ionization"]
        if avalanche["model"] == "none" or avalanche.get("driving_force") != "quasi_fermi_gradient":
            raise DeckEmitError("E409", file="sidecar", detail="avalanche profile requires active GradQF avalanche")
        bundle = AVALANCHE_PROFILES[profile]
        for key, value in bundle["mesh_geometry"].items():
            if key in sidecar.get("mesh_geometry", {}) and sidecar["mesh_geometry"][key] != value:
                raise DeckEmitError("E409", file="sidecar", detail="partial avalanche profile geometry override")
        _apply_avalanche_profile(stage.deck, profile, stage.math_cfg)
        stage.entry["sidecar_overrides"].append("avalanche_current_support_profile")
        _decision(stage.decisions, "avalanche_current_support_profile", profile,
                  "solver.impact_ionization + mesh_geometry", bundle,
                  "Explicit atomic discretization; coefficients and physical models unchanged", "W207", stage.index)


def apply_two_terminal_population(stage: StageControls, *, contacts, mesh, current, options, sidecar):
    sweep = stage.deck["sweep"]
    population_solver = stage.deck["solver"]
    if not supports_two_terminal_population(contacts, mesh, population_solver, stage.kind, current, sweep,
                                            pn2d=options.pn2d_population):
        requirement = "Anode and Cathode" if options.pn2d_population else "two distinct contacts"
        raise DeckEmitError("E407", detail=f"Population voltage control requires classical Si and ohmic {requirement}")
    population_solver.update(state_variables="potential_density", quasi_fermi_reference="none",
                             primary_variable_coordinates="unit", quasi_fermi_update_limit_V=0.0,
                             continuity_row_scaling={"enabled": False})
    if "Gas" in mesh["materials"]:
        if options.compensated_population:
            raise DeckEmitError("E407", detail="Compensated population requires semiconductor nodes throughout")
        # A barycentric node volume includes ambient area at shared nodes.
        # Keep the electrostatic and recombination boxes on the Si side.
        stage.deck["mesh_geometry"].update(cell_box_policy="average_intersection",
                                           poisson_permittivity_policy="cell_material")
        stage.deck["discretization"] = {"poisson_charge_volume_policy": "material_local_box"}
        population_solver["recombination_volume_policy"] = "material_local_box"
        _decision(stage.decisions, "Si/Gas", mesh["materials"], "discretization",
                  stage.deck["discretization"], "Integrate charge and recombination in Si only",
                  stage=stage.index)
        if stage.method == "poisson_only" and stage.kind == "initial":
            sweep["initialization"] = {"mode": "poisson_block", "poisson_max_iter": stage.cmd_iterations}
    if stage.kind == "load":
        if options.compensated_population:
            raise DeckEmitError("E407", detail="Compensated population replay is not supported")
        # Keep the saved densities and coordinates. Evaluate currents at those
        # values without inserting an extra Newton solve into the script.
        sweep["frozen_state_compute_current"] = True
        _decision(stage.decisions, "Load", True, "sweep.frozen_state_compute_current", True,
                  "Evaluate terminal currents from the restored two-terminal state", stage=stage.index)
        return
    if options.compensated_population:
        population_solver["compensated_population_state"] = True
    if stage.method != "poisson_only":
        if not stage.math_cfg["rel_err_control"]:
            raise DeckEmitError("E407", detail="Population stopping requires RelErrControl")
        update = population_metric(stage.math_cfg, pn2d=True)
        population_solver.update(method="newton", warm_start=True,
                                 population_stopping_rule="native_approx",
                                 population_update_convergence=update)
        if stage.line_damping == 1.0 and stage.not_damped >= population_solver["max_iter"]:
            population_solver["line_search"] = False
            _decision(stage.decisions, "LineSearchDamping/NotDamped", [stage.line_damping, stage.not_damped],
                      "solver.line_search", False, "Use undamped Newton for this CMD stage", stage=stage.index)
        for gate in ("carrier_row_convergence", "global_continuity_closure"):
            population_solver.setdefault(gate, {})["mode"] = "report"
        if "block_absolute_convergence" in population_solver:
            population_solver["block_absolute_convergence"]["mode"] = "report"
        _decision(stage.decisions, "RelErrControl", True, "solver.population_update_convergence", update,
                  ("Record the update metric only; compensated Newton stops on residuals"
                   if options.compensated_population else
                   "Use the CMD relative update threshold; native RhsMin mapping is unavailable on this path"),
                  stage=stage.index)
    if stage.entry["kind"] == "sweep" and stage.method == "poisson_only":
        raise DeckEmitError("E407", detail="Population sweep requires coupled continuity equations")
    origin = "PN2D population" if options.pn2d_population else "--two-terminal-population"
    _decision(stage.decisions, origin, True, "solver.primary_variable_coordinates", "unit",
              "Scale the primary potential and concentrations with the existing Unit references", stage=stage.index)
    mobility = population_solver["mobility"]
    avalanche = population_solver["impact_ionization"]
    if ("Gas" in mesh["materials"] and not options.pn2d_population
            and mobility["model"] == "masetti_field"
            and mobility.get("high_field_driving_force") == "quasi_fermi_gradient"
            and avalanche["model"] == "none" and not sidecar):
        # Form the nonlinear saturation factor at each element vertex before
        # averaging edge fluxes. Use the same box segments in the Jacobian.
        mobility.update(edge_averaging="element_box",
                        high_field_gradient_discretization="element_box_vertex",
                        jacobian_field_derivatives=True)
        population_solver.setdefault("region_resolved_interface_assembly", {})[
            "transport_edge_geometry"] = "element_box"
        _decision(stage.decisions, "Si/Gas GradQuasiFermi", mobility["model"],
                  "solver.mobility.high_field_gradient_discretization", "element_box_vertex",
                  "Evaluate high-field saturation before box-weighted edge averaging",
                  stage=stage.index)
    qualified_recipe = (options.compensated_population
            and not (sidecar is not None and set(sidecar) & {
                "solver", "mesh_geometry", "avalanche_current_support_profile",
                "high_field_gradient_discretization"})
            and population_solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
            and mobility["model"] == "masetti_field"
            and mobility.get("high_field_driving_force") == "quasi_fermi_gradient"
            and avalanche["model"] == "van_overstraeten"
            and avalanche.get("driving_force") == "quasi_fermi_gradient"
            and not stage.math_cfg.get("aval_postprocessing")
            and population_solver.get("arithmetic_precision", "double") == "double")
    if options.compensated_population and avalanche["model"] != "none" and not mesh["qualification"]["non_obtuse"]:
        if not (qualified_recipe and options.pn2d_obtuse_qualification):
            raise DeckEmitError(
                "E407", detail="Compensated PN2D avalanche requires a non-obtuse mesh or a qualified obtuse input")
    if qualified_recipe:
        profile = PN2D_OBTUSE_PROFILE if options.pn2d_obtuse_qualification else "element_edge_sg_gss_laux"
        bundle = _apply_avalanche_profile(stage.deck, profile, stage.math_cfg)
        mobility["high_field_gradient_discretization"] = "transport_cell_vector"
        reason = (f"Apply the qualified assembled-edge bundle for {options.pn2d_obtuse_qualification}"
                  if options.pn2d_obtuse_qualification
                  else "Apply the complete qualified bundle on the non-obtuse mesh")
        label = "PN2D GradQF avalanche" if options.pn2d_population else "Two-terminal GradQF avalanche"
        _decision(stage.decisions, label, profile,
                  "solver.impact_ionization + mesh_geometry", bundle,
                  reason, stage=stage.index)
