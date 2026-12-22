"""Bind the original STI silicon IALMob deck to its audited projected geometry."""

from copy import deepcopy
from decimal import Decimal
from hashlib import sha256
import json

from sentaurus_parameter_ir import parse_parameter_ir

from ..transport_controls import bind_terminal_roles
from .support import RunError
from .slot_ialmob import _blocks, _require, ialmob_family_coefficients

_MODELS = {
    "EffectiveIntrinsicDensity.OldSlotboom",
    "Mobility.Enormal",
    "Mobility.HighFieldSaturation",
    "Recombination.Avalanche",
    "Recombination.SRH",
}
_NATIVE_MODELS = {
    "Mobility": [{"name": "HighFieldSaturation"},
                 {"name": "Enormal", "args": [{"name": "IALMob", "args": [{"name": "AutoOrientation"}]}]}],
    "EffectiveIntrinsicDensity": [{"name": "OldSlotboom"}],
    "Recombination": [{"name": "SRH", "args": [{"name": "DopingDependence"}]}, {"name": "Avalanche"}],
}


def sti_terminal_roles(ir, profile):
    required = ("drain", "source", "gate", "substrate", "Psub")
    mapping = profile.get("terminal_roles", {key: key for key in required})
    try:
        roles = bind_terminal_roles(ir, required, mapping)
    except ValueError as error:
        raise RunError("E407", str(error)) from error
    drain = roles["drain"]
    contacts = {e["name"]: e for e in ir["electrodes"]}
    _require(all(e["voltage_V"] == 0 for e in contacts.values()) and
             contacts[drain]["attributes"] == {"resist_ohm_um": 1e12} and
             all(not e["attributes"] for name, e in contacts.items() if name != drain),
             "STI BV requires the audited electrodes and drain series resistance")
    stages = [stage for stage in ir["stages"] if stage["kind"] == "sweep"]
    _require(len(stages) == 1 and stages[0].get("goal", {}).get("contact") == drain and
             not stages[0].get("additional_goals") and
             stages[0]["goal"].get("voltage_V", 0) > 0, "STI BV requires one positive drain voltage sweep")
    return roles


def validate_sti_terminals(binding, mesh):
    """Verify the role map on the projected device, after metal reduction."""
    adjacency = {contact["name"]: set(contact["adjacent_materials"]) for contact in mesh["contacts"]}
    for role, name in binding["terminal_roles"].items():
        expected = {"SiO2"} if role == "gate" else {"Si"}
        _require(adjacency.get(name) == expected, f"STI {role} does not match projected terminal {name}")


def bind_sti_ialmob(ir, cmd, profile):
    physics = ir["physics"]
    math = ir["math"]
    scope = physics["scoped"]
    _require(ir["verdict"]["fatal_ids"] == ["E106"] and len(ir["errors"]) == 1 and
             ir["errors"][0]["text"] == "Enormal(IALMob)", "STI IALMob expects only its IALMob input gate")
    _require(physics["temperature_K"] == 300 and not physics["fixed_charges"] and
             not physics["global"] and len(scope) == 1 and scope[0]["scope"] == "Material" and
             scope[0]["target"] == "Silicon", "STI IALMob requires one 300 K silicon physics scope")
    models = scope[0]["models"]
    _require(len(models) == len(_NATIVE_MODELS) and
             {m["model"]: m.get("args", []) for m in models} == _NATIVE_MODELS and
             {m["key"] for m in physics["effective"]} == _MODELS, "STI IALMob physics differs from the audited models")
    _require(math.get("arithmetic_precision") == "extended80" and
             math.get("avalanche_density_grad_qf") is True and math.get("element_volume_avalanche") is True and math["aval_derivatives"],
             "STI IALMob requires ExtendedPrecision, AvalDensGradQF and ElementVolumeAvalanche")
    roles = sti_terminal_roles(ir, profile)
    paths = {key: (cmd.parent / ir["files"][key]["resolved"]).resolve(strict=True)
             for key in ("grid", "parameter")}
    for key, path in paths.items():
        _require(sha256(path.read_bytes()).hexdigest() == profile[f"{key}_sha256"],
                 f"STI {key} differs from the bound input")
    for key in ("geometry", "avalanche", "couples"):
        paths[key] = (cmd.parent / profile[key]).resolve(strict=True)
    transport = json.loads(paths["geometry"].read_bytes())
    source = json.loads(paths["avalanche"].read_bytes())
    _require(transport["schema"] == "vela.ialmob.transport_geometry.v1" and
             transport.get("surface_rule") == "sti_partial_layer" and
             source["schema"] == "vela.ialmob.observed_avalanche_geometry.v1" and
             source.get("source_volume_policy") == "clipped_element_voronoi" and
             transport["node_count"] == source["node_count"] and transport["cell_count"] == source["cell_count"],
             "STI requires independently bound IALMob and clipped avalanche measures")
    par = parse_parameter_ir(paths["parameter"])
    families = ialmob_family_coefficients(par, True)
    hfs = _blocks(par, "STI IALMob", "Silicon", "HighFieldDependence")
    _require([Decimal(v) for v in hfs["alpha"]] == [0, 0] and
             [Decimal(v) for v in hfs["Vsat_Formula"]] == [1, 1],
             "STI IALMob requires the audited high-field saturation model")
    high = {}
    for i, carrier in enumerate(("electron", "hole")):
        high[f"{carrier}_field_beta"] = hfs["beta0"][i]
        high[f"{carrier}_saturation_velocity_cm_s"] = hfs["vsat0"][i]
    ial = {
        "geometry_file": str(paths["geometry"]), "avalanche_geometry_file": str(paths["avalanche"]),
        "effective_electrodes": [roles[key] for key in ("drain", "source", "Psub", "substrate")],
        "crystal_x": profile["crystal_x"], "crystal_y": profile["crystal_y"],
        "reference_density_cm3": 0, "high_field": True,
        "decimal_coefficients": {"high_field": high},
    }
    for carrier, values in families.items():
        field = f"{carrier}_parameters_cm"
        ial[field] = {name: {key: float(value) for key, value in coefficients.items()}
                      for name, coefficients in values.items()}
        ial["decimal_coefficients"][field] = values
    qualified = deepcopy(ir)
    model = next(m for m in qualified["physics"]["effective"] if m["key"] == "Mobility.Enormal")
    model.update(status="supported", vela="solver.mobility.model=ialmob")
    model.pop("finding_id")
    qualified["errors"] = []
    qualified["verdict"] = {"accepted": True, "exit_code": 0, "fatal_ids": []}
    return qualified, {
        "terminal_roles": roles,
        "mobility": {"model": "ialmob", "high_field_driving_force": "quasi_fermi_gradient",
                     "doping_concentration_basis": "total_impurity", "ialmob": ial, **{key: float(value) for key, value in high.items()}},
        "counts": [transport["node_count"], transport["cell_count"]],
        "geometry": {"carrier_transport_couple_profile": "slot_ldmos_external_averagebox",
                     "external_averagebox_couples_file": str(paths["couples"]),
                     "external_averagebox_expected_edges": profile["couple_count"]},
        "inputs": {k: {"path": str(v), "sha256": sha256(v.read_bytes()).hexdigest()} for k, v in paths.items()},
    }
