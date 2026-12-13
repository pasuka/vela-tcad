"""SLOT stage controls and load-line bindings for qualified inputs."""
from __future__ import annotations

from copy import deepcopy

from .common import DeckEmitError, StageControls, _decision
from ..transport_controls import population_metric
from ..cmd_parser.syntax import SourceNumber
from .coefficients import _set, slot_idvd_coefficients


def apply_idvd_population(deck, report, temperature, decisions):
    """Select the qualified SLOT discretization after projecting the physical model."""
    solver = deck["solver"]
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
    for key, literal in slot_idvd_coefficients(report, temperature).items():
        _set(deck, "solver." + key, SourceNumber(literal))
    _decision(decisions, "Fermi", True, "solver.carrier_statistics.model",
              "fermi_dirac_joyce_dixon", "Use the verified SLOT Fermi approximation")
    _decision(decisions, "SLOT IdVd", "ExtendedPrecision with Fermi and PhuMob",
              "solver.state_variables", "potential_density",
              "Use Unit-scaled populations and effective-band SG")


def apply_idvd_controls(stage: StageControls, avalanche_model):
    if (stage.kind == "sweep" and stage.method == "newton"
            and avalanche_model == "none"):
        stage.deck["solver"]["linear_refinement_iterations"] = 6
        _decision(stage.decisions, "SLOT IDSAT", "PhuMob without avalanche",
                  "solver.linear_refinement_iterations", 6,
                  "Allow extra corrections with the same factors when the linear accuracy gate requires them",
                  stage=stage.index)
    if (stage.method == "newton" and
            stage.math_cfg.get("not_damped", 0) >= stage.cmd_iterations and stage.math_cfg.get("line_search_damping", 1) == 1):
        stage.deck["solver"]["line_search"] = False
        _decision(stage.decisions, "NotDamped", stage.math_cfg["not_damped"], "solver.line_search", False,
                  "Use full coupled Newton updates for this CMD stage", stage=stage.index)


def apply_extended_update(stage: StageControls):
    if not stage.math_cfg["rel_err_control"]:
        raise DeckEmitError("E407", detail="SLOT extended80 update stopping requires RelErrControl")
    update = stage.deck["solver"].setdefault("population_update_convergence", {})
    update.update(population_metric(stage.math_cfg))
    _decision(stage.decisions, "RelErrControl", True, "solver.population_update_convergence",
              update, "Use the CMD update metric for the bound SLOT stage", stage=stage.index)


def bind_load_line(stage: StageControls, sweep, reference, resistance, *,
                   slot_load_line, extrapolate):
    circuit = deepcopy(reference["sweep"]["external_circuit"])
    if circuit["resistance_ohm_um"] != resistance:
        raise DeckEmitError("E409", file="sidecar", detail="SLOT reference and CMD resistor differ")
    circuit["resistance_ohm_um"] = resistance
    circuit["max_iterations"] = stage.cmd_iterations
    circuit.get("coupled_update_convergence", {}).pop("diagnostic_csv", None)
    if slot_load_line:
        _decision(stage.decisions, "Extrapolate", extrapolate,
                  "sweep.external_circuit.coupled_state_predictor",
                  circuit.get("coupled_state_predictor"),
                  "Use the qualified SLOT load-line predictor", stage=stage.index)
    sweep["external_circuit"] = circuit
    if "boundary_control" in reference["sweep"]:
        sweep["boundary_control"] = deepcopy(reference["sweep"]["boundary_control"])
