"""Trace Physics choices to emitted stages, without adding fields to solver inputs."""
from __future__ import annotations

from ..physics_selection import bind_physics
from ..transport_controls import polysilicon_gate

# Keep material operands separate from activation. A PAR value alone does not
# select an equation, and a Poisson-only deck can still carry transport data.
_MODEL_KEYS = (
    "temperature_K", "carrier_statistics", "bandgap_narrowing", "mobility", "mun_cm2_V_s", "mup_cm2_V_s",
    "recombination", "srh_doping_dependence", "tau_n_s", "tau_p_s",
    "recombination_materials", "auger_excess_product", "auger_with_generation",
    "auger_density_dependence", "auger_cn_cm6_per_s",
    "auger_cp_cm6_per_s", "impact_ionization", "band_to_band",
    "electron_quantum_potential", "hole_quantum_potential",
)


def physics_resolution(result, defaults=None):
    """Record input selectors, bindings and the *final* deck after all overrides."""
    context = result._context
    ir, mesh, materials = context["ir"], context["mesh"], context["report"]
    physics = ir["physics"]
    names = [entry["name"] for entry in ir["electrodes"]]
    sti = materials.get("sti_ialmob") or {}
    roles = dict(sti.get("terminal_roles", {}))
    if not roles and (gate := polysilicon_gate(mesh, names)):
        roles["gate"] = gate
    projection = "cmd_par"
    if context.get("slot_context"):
        projection = "slot_reference"
    elif sti:
        projection = "sti_ialmob"
    elif materials.get("slot_idvd_population_coordinates"):
        projection = "slot_phumob"
    report = {
        "schema": "vela.physics_resolution.v1",
        "cmd_sha256": result.stage_plan["cmd"]["sha256"],
        "electrodes": names,
        "terminal_roles": roles,
        "models": [dict(item, origin=(defaults or {}).get(item["key"], "cmd"))
                   for item in physics["effective"]],
        "bindings": bind_physics(physics, mesh["regions"]),
        "parameter_sources": {key: materials[key] for key in ("parameter_file", "default_library")
                              if key in materials},
        "parameters": materials.get("solver_parameters", []),
        "configuration": result.stage_plan["inputs"].get("configuration"),
        "stages": [],
    }
    regional = {d["stage"]: d["vela_value"] for d in result.decisions
                if d["keyword"] == "Effective regional Physics"}
    for stage, deck, group in zip(result.stage_plan["stages"], result.decks, result.solve_groups, strict=True):
        solver = deck["solver"]
        index = stage["index"]
        report["stages"].append({
            "index": index, "deck": stage["deck"], "method": solver["method"],
            "equations": [step["equations"] for step in group],
            "swept_contact": deck["sweep"]["contact"],
            "projection": projection,
            "solver": {key: solver[key] for key in _MODEL_KEYS if key in solver},
            "overrides": [key for key in stage["sidecar_overrides"]
                          if key.startswith("solver.") and key.split(".")[1] in _MODEL_KEYS],
            "regions": regional.get(index, []),
        })
    return report
