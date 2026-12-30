"""Explain Math/Solve resolution from the actual final stage decks.

Keep provenance outside the solver inputs. A profile may replace an earlier
decision, and a rebased sweep must describe its new starting state.
"""
from __future__ import annotations

from copy import deepcopy

from ..transport_controls import population_metric
from .math_controls import stage_controls

_STAGE_KEYS = ("iterations", "line_search_damping", "not_damped", "extrapolate")
_SOLVER_KEYS = (
    "method", "state_variables", "primary_variable_coordinates", "coupled_operator",
    "arithmetic_precision", "require_end_to_end_precision", "extended80_stage_profile",
    "linear_solver", "max_iter",
    "reltol", "abstol", "warm_start", "line_search", "line_search_mode",
    "damping_factor", "bank_rose", "max_update", "quasi_fermi_update_limit_V",
    "compensated_population_state", "electron_quantum_potential",
    "population_update", "population_derivative_recovery", "population_linear_defect",
    "population_stopping_rule", "population_update_convergence", "carrier_row_convergence",
    "block_absolute_convergence", "global_continuity_closure",
)
_CIRCUIT_KEYS = (
    "solver", "max_iterations", "coupled_line_search_mode", "coupled_update_convergence",
    "coupled_equation_tolerance", "load_line_tolerance_V", "load_line_convergence_mode",
    "physical_acceptance_mode", "bvmethods_density_refinement", "coupled_step_control", "coupled_state_predictor", "coupled_qf_recenter",
    "coupled_initial_outer_step_V", "coupled_min_outer_step_V", "coupled_max_outer_step_V",
    "coupled_outer_growth_factor", "coupled_outer_shrink_factor",
)


def _select(data, keys):
    return {key: deepcopy(data[key]) for key in keys if key in data}


def _stopping(math_cfg, solver, circuit):
    # Inspect the consumer, not the presence of a keyword in the CMD. A
    # coupled load line has its own metric, even with a population inner solve.
    coupled = circuit.get("solver") == "coupled_newton"
    population = (solver.get("state_variables") == "potential_density" and
                  solver.get("population_stopping_rule") == "native_approx")
    metric, target, role = {}, None, "unmapped"
    if solver["method"] in ("poisson_only", "frozen_state"):
        role = "not_applicable"
    elif coupled:
        target = "sweep.external_circuit.coupled_update_convergence"
        metric = circuit.get("coupled_update_convergence", {})
        role = "native_approx" if population else metric.get("mode", "off")
    else:
        if population:
            metric = solver.get("population_update_convergence", {})
            target = "solver.population_update_convergence"
            role = "native_approx"
        # NewtonSolver::solve and solvePopulation dispatch these cases before
        # the ordinary update test, whether or not a metric is in the deck.
        if solver.get("electron_quantum_potential", {}).get("coupling_mode") == "monolithic_box":
            role = "four_field_residual"
        elif solver.get("state_variables") == "potential_density" and solver.get("compensated_population_state"):
            role = "compensated_population_residual"
    if (role == "native_approx" and solver.get("arithmetic_precision") == "extended80"
            and solver.get("require_end_to_end_precision")):
        role = "extended80_update"
    requested = population_metric(math_cfg)
    operands = {}
    for name, value in requested.items():
        item = {"requested": value}
        if name in metric:
            item.update(target=f"{target}.{name}", configured=metric[name],
                        status="matches" if metric[name] == value else "overridden")
        else:
            item["status"] = "not_emitted"
        operands[name] = item
    return {"update_role": role, "metric_path": target, "operands": operands,
            "native_equivalence": False,
            "rhs_min": {"mapped": False, "requests": [
                row for row in math_cfg["ignored"] if row["finding_id"] == "W115"]}}


def math_resolution(result, sources=None):
    """Return only emitted fields. Absent fields retain runner-specific defaults."""
    plan = result.stage_plan
    ir = result._context["ir"]
    math_cfg = ir["math"]
    report = {"schema": "vela.math_resolution.v1", "cmd_sha256": plan["cmd"]["sha256"],
              "source": sources or [], "math": math_cfg, "threads": plan["threads"],
              "exit_on_failure": plan["exit_on_failure"], "stages": []}
    explicit = {item["keyword"].lower().lstrip("-") for item in sources or ()}
    for entry, deck, group in zip(plan["stages"], result.decks,
                                  result.solve_groups, strict=True):
        solver, sweep = deck["solver"], deck["sweep"]
        circuit = sweep.get("external_circuit", {})
        source = group[-1]
        controls = stage_controls(math_cfg, source)
        origins = {}
        for key in controls:
            if source.get(key) is not None:
                origins[key] = "Solve"
            elif key not in math_cfg:
                origins[key] = "emitter_default"
            elif sources is None:
                origins[key] = "IR.Math"
            elif key.replace("_", "") in explicit:
                origins[key] = "Math"
            else:
                origins[key] = "parser_default"
        stage = {"index": entry["index"], "deck": entry["deck"], "kind": entry["kind"],
                 "solve": [_select(s, ("index", "statement_index", "equations", *_STAGE_KEYS))
                           for s in group],
                 "requested": controls, "origins": origins,
                 "sidecar_overrides": entry["sidecar_overrides"],
                 "solver": _select(solver, _SOLVER_KEYS),
                 "input_state": entry["input_state"],
                 "requested_equations": source.get("equations", []),
                 "step_control": source.get("t_control"),
                 "break_conditions": entry.get("break", {}),
                 "decimal_update_references": deck.get("decimal_stage_controls", {}).get(
                     "solver", {}).get("population_update_convergence"),
                 "sweep": _select(sweep, ("initialization", "step_growth_mode", "min_step",
                                           "max_step", "initial_step", "shrink_factor", "growth_factor")),
                 "newton_history": sweep.get("diagnostics", {}).get("newton_history"),
                 "max_retries": sweep.get("max_retries"),
                 "predictor": sweep.get("continuation", {}).get("predictor"),
                 "external_circuit": _select(circuit, _CIRCUIT_KEYS),
                 "stopping": _stopping(math_cfg, solver, circuit),
                 "derivatives": {"generic_mapping": False,
                     "avalanche": solver.get("impact_ionization", {}).get("source_jacobian")}}
        report["stages"].append(stage)
    return deepcopy(report)
