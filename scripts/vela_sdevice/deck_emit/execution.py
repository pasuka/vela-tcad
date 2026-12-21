"""Resolve physical Solve stages and their checkpoint dependencies."""

from __future__ import annotations

from ..transport_controls import group_stages
from .common import DeckEmitError


def _population_seed(groups):
    """The qualified population profile uses one Poisson seed and one full DD solve."""
    if len(groups) < 3 or any(len(group) != 1 for group in groups[:3]):
        return False
    seed, carrier, coupled = (group[0] for group in groups[:3])
    return (all(s["kind"] == "initial" for s in (seed, carrier, coupled))
            and seed["statement_index"] + 1 == carrier["statement_index"] == coupled["statement_index"] - 1
            and not any(s["outputs"]["plot_files"] for s in (seed, carrier))
            and seed["equations"] == ["Poisson"]
            and set(carrier["equations"]) == {"Poisson", "Electron"}
            and set(coupled["equations"]) == {"Poisson", "Electron", "Hole"})


def execution_groups(stages, *, split_electron_initialization, quantum, population_seed=False):
    """Keep the IR in command order. Only a leading Poisson seed may be folded."""
    groups = group_stages(stages, split_electron_initialization=split_electron_initialization)
    folded = None
    if population_seed and not split_electron_initialization and _population_seed(groups):
        folded = groups[1][0]
        groups[:3] = [[groups[0][0], folded, groups[2][0]]]
    for group in groups:
        for stage in group:
            if stage["kind"] not in ("initial", "sweep"):
                continue
            names = stage["equations"]
            equations = set(names)
            if "eQuantumPotential" in equations:
                if not quantum:
                    raise DeckEmitError("E407", detail="Solve eQuantumPotential requires Physics eQuantumPotential")
                equations.remove("eQuantumPotential")
            if len(names) != len(set(names)) or not (
                equations == {"Poisson", "Electron", "Hole"}
                or (equations == {"Poisson"} and ("eQuantumPotential" not in names or stage is not group[-1]))
                or stage is folded
                or (split_electron_initialization and stage["index"] == 1
                    and equations == {"Poisson", "Electron"})
            ):
                raise DeckEmitError("E407", detail=f"unsupported equation set at line {stage.get('line')}: {names}")
    return groups


def link_population_secants(stages, decks, parents, accepted_controls, external):
    """Retain both accepted points across compatible voltage segments and Load."""
    for index, parent in parents.items():
        while stages[parent]["kind"] == "load" and parent in parents:
            parent = parents[parent]
        before, after = decks[parent], decks[index]
        a, b = before["sweep"], after["sweep"]
        if (stages[parent]["kind"] != "sweep" or stages[index]["kind"] != "sweep"
                or parent in accepted_controls or before["solver"] != after["solver"]
                or before["solver"]["method"] != "newton"
                or before["solver"].get("arithmetic_precision", "double") != "double"
                or before["solver"].get("coupled_operator", "legacy") != "legacy"
                or any(s["mode"] != "iv" or any(k in s for k in (
                    "external_circuit", "fixed_contact_current", "voltage_to_current", "voltage_goals"))
                       for s in (a, b))
                or a["contact"] != b["contact"] or a["stop"] != b["start"]
                or (a["stop"] - a["start"]) * (b["stop"] - b["start"]) <= 0):
            continue
        expected = [dict(c, bias=a["stop"]) if c["name"] == a["contact"] else c
                    for c in before["contacts"]]
        if expected != after["contacts"]:
            continue
        # Use the final producer name after Save and check for aliases.
        name = stages[parent]["output_state"] + ".secant.h5"
        if (any(s["output_state"].casefold() == name.casefold() for s in stages)
                or any(f and f.casefold() == name.casefold() for f in external)):
            raise DeckEmitError("E407", detail=f"checkpoint would be overwritten: {name}")
        a["write_secant_file"] = b["resume_secant_file"] = name


def resolve_dependencies(plan, external):
    """Resolve by the final names after Save has renamed the producing stage."""
    reserved = {s.casefold() for s in external if s}
    producers, parents = {}, {}
    for entry in plan["stages"]:
        state = entry["output_state"]
        key = state.casefold()
        if key in reserved or key in producers:
            raise DeckEmitError("E407", detail=f"checkpoint would be overwritten: {state}")
        parent = entry["input_state"]
        if parent and parent not in external:
            if parent.casefold() not in producers:
                raise DeckEmitError("E407", detail=f"no earlier producer for {parent}")
            parents[entry["index"]] = producers[parent.casefold()]
        producers[key] = entry["index"]
    return parents


def solve_resolution(result):
    """Record command locations, actual runner choices and the state graph."""
    statements = result._context["ir"]["solve"]["statements"]
    stages = []
    for entry, deck, group in zip(result.stage_plan["stages"], result.decks, result.solve_groups, strict=True):
        source = group[-1]
        stages.append({
            "index": entry["index"], "kind": entry["kind"],
            "commands": [{"ir_index": s["index"], "statement": s["statement_index"],
                          "line": s.get("line"), "equations": s["equations"]} for s in group],
            "method": deck["solver"]["method"],
            "input_stage": result.input_stages.get(entry["index"]), "input_state": entry["input_state"],
            "output_state": entry["output_state"],
            "current_mode_contacts": source.get("current_mode_contacts", []),
            "goals": ([source["goal"]] if "goal" in source else []) + source.get("additional_goals", []),
            "current_file": entry["current_file"], "csv": entry["csv"],
            "plot": entry["vtu_write"], "current_plot": entry["plt_write"],
        })
        if len(group) == 3:
            stages[-1]["initialization_policy"] = "poisson_seed_then_full_dd"
    return {"schema": "vela.solve_resolution.v1", "stages": stages,
            "directives": [s for s in statements if s["kind"] in ("set", "save", "load", "new_current_prefix")]}
