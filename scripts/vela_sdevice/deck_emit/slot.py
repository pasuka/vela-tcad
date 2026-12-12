"""SLOT stage controls and load-line bindings for qualified inputs."""
from __future__ import annotations

from copy import deepcopy

from .common import DeckEmitError, StageControls, _decision
from ..transport_controls import population_metric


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
