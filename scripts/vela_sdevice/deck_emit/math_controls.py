"""Compile Math controls without selecting or replacing physical models."""
from __future__ import annotations

from copy import deepcopy

from ..cmd_parser.solve import active_bank_rose_threshold
from .common import DeckEmitError, _decision


def stage_controls(math_cfg, source):
    """Resolve per-Solve operands before applying numerical profiles."""
    return {key: source[key] if source.get(key) is not None else math_cfg.get(key, default)
            for key, default in (("iterations", 50), ("line_search_damping", 1.0),
                                 ("not_damped", 1000), ("extrapolate", False))}


def apply_population_rhs_controls(stage, math_cfg):
    """Explicitly consume recorded CMD values. RhsMax is transient-only."""
    solver = stage.deck["solver"]
    if solver["method"] in ("poisson_only", "frozen_state"):
        return False
    bv = solver.get("coupled_operator") == "bvmethods_tri3_qf"
    if (solver["method"] != "newton"
            or solver.get("state_variables", "potential_density" if bv else "") != "potential_density"
            or solver.get("primary_variable_coordinates", "unit" if bv else "") != "unit"
            or solver.get("population_stopping_rule", "native_approx" if bv else "") != "native_approx"
            or solver.get("compensated_population_state") or solver.get("poisson_electron_initialization")
            or "decimal_stage_controls" in stage.deck):
        raise DeckEmitError("E407", detail=f"Incompatible population RHS controls at stage {stage.index}")
    names = {key.replace("_", ""): key for key in (
        "rhs_min", "rhs_min_factor", "rhs_factor", "rhs_max_q", "update_max", "update_increase",
        "rhs_and_update_convergence", "check_rhs_after_update")}
    controls = {}
    for item in math_cfg.get("ignored", []):
        key = names.get(item["keyword"].lower())
        if not key:
            continue
        value = item["value"]
        if key in ("rhs_and_update_convergence", "check_rhs_after_update"):
            controls[key] = value == "true"
        else:
            controls[key] = float(value.replace("D", "e").replace("d", "e"))
    if not controls or "population_rhs_convergence" in solver:
        raise DeckEmitError("E407", detail="Missing CMD RHS controls or conflicting solver overrides")
    solver["population_rhs_convergence"] = controls
    _decision(stage.decisions, "--population-rhs-controls", True, "solver.population_rhs_convergence",
              controls, "Opt-in DC mapping of recorded Math values, superseding their parser warnings",
              stage=stage.index)
    return True


def apply_population_linear_defect(stage, value):
    """Apply the request after operator selection and before filling default keys."""
    if value is None:
        return False
    flag = "--population-linear-defect"
    if value not in ("eft", "mp100"):
        raise DeckEmitError("E407", detail=f"{flag} must be eft or mp100")
    solver = stage.deck["solver"]
    if solver["method"] in ("poisson_only", "frozen_state"):
        return False
    if not (solver["method"] == "newton"
            and solver.get("state_variables") == "potential_density"
            and solver.get("coupled_operator", "legacy") == "legacy"
            and solver.get("primary_variable_coordinates") == "unit"):
        raise DeckEmitError("E407", detail=f"{flag} requires legacy Unit population Newton at stage {stage.index}")
    if solver.get("population_linear_defect", value) != value:
        raise DeckEmitError("E407", detail=f"{flag} conflicts with the configured defect at stage {stage.index}")
    solver["population_linear_defect"] = value
    _decision(stage.decisions, flag, value, "solver.population_linear_defect", value,
              "Select the original-system linear defect calculation", stage=stage.index)
    return True


def mixed_population_policy(math_cfg, options):
    """Resolve the precision contract before mesh import and during standalone deck emission."""
    precision = math_cfg.get("arithmetic_precision", "double")
    legacy = getattr(options, "pn2d_population", False)
    generic = getattr(options, "two_terminal_population", False)
    if getattr(options, "allow_mixed_extended80", False):
        if (precision == "extended80" and not generic and not legacy
                and not getattr(options, "compensated_population", False)):
            # Region overrides from PAR are known only after material binding.
            # emit() must reject this choice if it did not bind regional laws.
            return "regional_qf_mixed"
        if (not generic or legacy or not getattr(options, "compensated_population", False)
                or precision != "extended80"):
            raise DeckEmitError("E407", detail="--allow-mixed-extended80 requires ExtendedPrecision(80), "
                                "regional QF or compensated two-terminal population")
        return "two_terminal_mixed_reference"
    if generic and precision != "double":
        raise DeckEmitError("E407", detail="--two-terminal-population requires double precision unless "
                            "the compensated mixed path is explicitly requested with --allow-mixed-extended80")
    if legacy and precision == "extended80":
        return "pn2d_mixed_reference"
    return None


def apply_precision(solver, math_cfg, *, mixed_population):
    if "arithmetic_precision" in math_cfg:
        solver["arithmetic_precision"] = math_cfg["arithmetic_precision"]
        if solver["arithmetic_precision"] == "extended80" and not mixed_population:
            solver["require_end_to_end_precision"] = True


def record_math_decisions(math_cfg, stages, strategies, decisions, *,
                          two_terminal, slot_idvd_population, bvmethods_profile):
    for keyword in ("digits", "rel_err_control", "err_ref_poisson_V", "err_ref_electron_cm3", "err_ref_hole_cm3"):
        if (math_cfg.get(keyword) is not None and not two_terminal
                and not strategies.population and not strategies.split_electron and not strategies.igbt_breakdown):
            _decision(decisions, keyword, math_cfg[keyword], None, None,
                      "Recorded without loosening Vela convergence tolerances", "W201")
    for ignored in math_cfg["ignored"]:
        _decision(decisions, ignored["keyword"], ignored["value"], None, None,
                  "Recorded and ignored", ignored["finding_id"])
    bank_rose_requested = any(active_bank_rose_threshold(stage, math_cfg) is not None
                              for stage in stages)
    if (not strategies.split_electron and not strategies.igbt_breakdown and not slot_idvd_population
            and not two_terminal and not strategies.bvmethods
            and not bvmethods_profile):
        for key in ("line_search_damping", "not_damped"):
            if key in math_cfg and not (key == "not_damped" and bank_rose_requested):
                _decision(decisions, key, math_cfg[key], None, None,
                          "Vendor damping is not implemented by the legacy emitter", "W201")


def apply_stage_math(math_cfg, solver, sweep, entry, decisions, index):
    """Apply stopping criteria and avalanche coupling before profile overrides."""
    if math_cfg["compute_ionization_integrals"]:
        diag = {"enabled": True}
        integral = math_cfg["break_at_ion_integral"]
        if integral:
            diag.update(break_rank=integral["rank"], break_value=integral["value"])
            entry.setdefault("break", {})["ionization_integral"] = deepcopy(integral)
        sweep.setdefault("diagnostics", {})["path_ionization_integrals"] = diag
    criteria = math_cfg["break_criteria"]
    if criteria:
        breakdown = {}
        for criterion in criteria:
            kind = criterion["kind"].lower()
            unit = "V" if kind == "voltage" else "A_per_um"
            contact = criterion["contact"]
            if contact not in entry["electrode_voltages_start_V"] or f"{kind}_contact" in breakdown:
                raise DeckEmitError("E407", detail=f"Expected one declared {kind} break contact")
            if kind == "voltage" and solver.get("arithmetic_precision") == "extended80":
                raise DeckEmitError("E407", detail="Voltage BreakCriteria require a double-precision stage")
            limits = {k: criterion[k] for k in (f"{mode}_val_{unit}" for mode in ("abs", "min", "max"))
                      if criterion.get(k) is not None}
            if (not limits or limits.get(f"abs_val_{unit}", 1) <= 0
                    or limits.get(f"min_val_{unit}", float("-inf")) >= limits.get(f"max_val_{unit}", float("inf"))):
                raise DeckEmitError("E407", detail=f"Invalid {kind} break limits for {contact}")
            stop = {"contact": contact, **limits}
            entry.setdefault("break", {})[kind] = [stop] if kind == "current" else stop
            breakdown[f"{kind}_contact"] = contact
            for key, value in limits.items():
                breakdown[f"{kind}_{key.replace('_val_', '_')}"] = value
        sweep["breakdown"] = breakdown
    if not math_cfg["aval_derivatives"] and "impact_ionization" in solver:
        solver["impact_ionization"]["source_jacobian"] = "frozen"
    if math_cfg.get("aval_postprocessing"):
        solver["impact_ionization"]["coupling_mode"] = "postprocess_only"
        _decision(decisions, "AvalPostProcessing", True,
                  "solver.impact_ionization.coupling_mode", "postprocess_only",
                  "Evaluate impact ionization without adding an avalanche source to the continuity equations",
                  stage=index)


def emit_decimal_controls(stage, command_temperature, *, slot_profile, fixed_slot_bias,
                          slot_context, slot_idvd_population, report):
    """Preserve decimal source values after all solver and sweep overrides."""
    from ..cmd_parser.syntax import SourceNumber
    from .common import _decimal
    from .coefficients import slot_idvd_coefficients

    sweep = stage.deck["sweep"]
    control_keys = ("start", "stop", "step", "initial_step", "min_step", "max_step",
                    "growth_factor", "shrink_factor")
    decimal_sweep = {key: str(_decimal(sweep[key])) for key in control_keys if key in sweep}
    if "external_circuit" in sweep:
        decimal_sweep["resistance_ohm_um"] = str(_decimal(sweep["external_circuit"]["resistance_ohm_um"]))
    temperature = stage.deck["solver"].get("temperature_K", 300)
    if isinstance(command_temperature, SourceNumber) and temperature == command_temperature:
        temperature = command_temperature
    decimal_solver = {"temperature_K": str(_decimal(temperature))}
    if slot_profile and (stage.kind == "initial" or fixed_slot_bias) and stage.method == "newton":
        update = stage.deck["solver"].get("population_update_convergence", {})
        references = {key: str(_decimal(update[key]))
                      for key in ("potential_reference_V", "electron_reference_cm3", "hole_reference_cm3")
                      if key in update}
        if references:
            decimal_solver["population_update_convergence"] = references
    if slot_context and slot_context.get("source_coefficients"):
        decimal_solver["slot_source_coefficients"] = slot_context["source_coefficients"]
        stage.deck["solver"]["extended80_stage_profile"] = slot_profile
    if slot_idvd_population:
        decimal_solver["slot_source_coefficients"] = slot_idvd_coefficients(report, temperature)
        stage.deck["solver"]["extended80_stage_profile"] = slot_profile
    stage.deck["decimal_stage_controls"] = {
        "contacts": {item["name"]: str(_decimal(item["bias"])) for item in stage.deck["contacts"]},
        "sweep": decimal_sweep,
        "solver": decimal_solver,
    }
    for key in ("bias_points", "vtk_bias_points"):
        if key in sweep:
            decimal_sweep[key] = [str(_decimal(value)) for value in sweep[key]]
