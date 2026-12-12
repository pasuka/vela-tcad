"""Compile Math controls without selecting or replacing physical models."""
from __future__ import annotations

from copy import deepcopy

from ..cmd_parser.solve import active_bank_rose_threshold
from .common import DeckEmitError, _decision


def apply_precision(solver, math_cfg, *, pn2d_population):
    if "arithmetic_precision" in math_cfg:
        solver["arithmetic_precision"] = math_cfg["arithmetic_precision"]
        if solver["arithmetic_precision"] == "extended80" and not pn2d_population:
            solver["require_end_to_end_precision"] = True


def record_math_decisions(math_cfg, stages, strategies, decisions, *,
                          pn2d_population, slot_idvd_population, bvmethods_profile):
    for keyword in ("digits", "rel_err_control", "err_ref_poisson_V", "err_ref_electron_cm3", "err_ref_hole_cm3"):
        if (math_cfg.get(keyword) is not None and not pn2d_population
                and not strategies.population and not strategies.split_electron and not strategies.igbt_breakdown):
            _decision(decisions, keyword, math_cfg[keyword], None, None,
                      "Recorded without loosening Vela convergence tolerances", "W201")
    for ignored in math_cfg["ignored"]:
        _decision(decisions, ignored["keyword"], ignored["value"], None, None,
                  "Recorded and ignored", ignored["finding_id"])
    bank_rose_requested = any(active_bank_rose_threshold(stage, math_cfg) is not None
                              for stage in stages)
    if (not strategies.split_electron and not strategies.igbt_breakdown and not slot_idvd_population
            and not pn2d_population and not strategies.bvmethods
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
        if len(criteria) != 1:
            raise DeckEmitError("E407", detail="runner supports only one Current break contact")
        criterion = criteria[0]
        entry.setdefault("break", {})["current"] = [{k: v for k, v in criterion.items()
            if k in ("contact", "abs_val_A_per_um", "min_val_A_per_um", "max_val_A_per_um") and v is not None}]
        breakdown = {"current_contact": criterion["contact"]}
        for old, new in (("abs_val_A_per_um", "current_abs_A_per_um"),
                         ("min_val_A_per_um", "current_min_A_per_um"), ("max_val_A_per_um", "current_max_A_per_um")):
            if criterion.get(old) is not None:
                breakdown[new] = criterion[old]
        sweep["breakdown"] = breakdown
    if not math_cfg["aval_derivatives"] and "impact_ionization" in solver:
        solver["impact_ionization"]["source_jacobian"] = "frozen"
    if math_cfg.get("aval_postprocessing"):
        solver["impact_ionization"]["coupling_mode"] = "postprocess_only"
        _decision(decisions, "AvalPostProcessing", True,
                  "solver.impact_ionization.coupling_mode", "postprocess_only",
                  "Evaluate impact ionization without adding an avalanche source to the continuity equations",
                  stage=index)
