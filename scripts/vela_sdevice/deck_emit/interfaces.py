"""Resolve CMD sheet charges and surface scattering on physical region pairs."""
from ..mesh_import import map_material
from .common import DeckEmitError, _decision, _finite
from .coefficients import _set, v2_key


class InterfaceTable:
    def __init__(self, mesh):
        self.regions = mesh["regions"]
        self.edges = {tuple(sorted(row["regions"])): row["edges"]
                      for row in mesh.get("region_interfaces", ())}
        self.qualified = "region_interfaces" in mesh

    def resolve(self, selector):
        scope, target = selector["scope"], selector["target"]
        names = [name.strip() for name in target.split("/")]
        if len(names) != 2 or not all(names):
            raise DeckEmitError("E407", detail=f"{scope} requires an A/B interface")
        groups = []
        for name in names:
            if scope == "RegionInterface":
                matches = [r for r in self.regions if r["name"] == name]
                if len(matches) != 1:
                    raise DeckEmitError("E407", detail=f"unknown or ambiguous interface region {name}")
            else:
                materials = ({"Nitride", "Si3N4"} if name.lower() in ("nitride", "si3n4")
                             else {map_material(name)})
                matches = [r for r in self.regions if r["material"] in materials]
            groups.append(matches)
        pairs = {}
        for first in groups[0]:
            for second in groups[1]:
                a, b = first["name"], second["name"]
                key = tuple(sorted((a, b)))
                if a != b and (not self.qualified or key in self.edges):
                    pairs.setdefault(key, (first, second))
        if not pairs:
            raise DeckEmitError("E407", detail=f"{scope} {target} has no adjacent region pair")
        if not self.qualified and len(pairs) > 1:
            raise DeckEmitError("E407", detail="reimport the mesh to resolve multiple interfaces")
        return [pairs[key] for key in sorted(pairs)]


def _bind_parameters(entries, pairs, selected, solver, decisions):
    # Resolve per edge pair before reducing to the single Lombardi law in the solver.
    values = {}
    for entry in entries:
        priority = entry["scope"] == "RegionInterface"
        matches = {tuple(sorted((a["name"], b["name"]))) for a, b in pairs.resolve(entry)}
        active = [pair for pair in sorted(selected) if tuple(sorted(pair)) in matches]
        if not active:
            raise DeckEmitError("E407", detail=f'{entry["target"]} has no scoped Enormal interface')
        for row in entry["parameters"]:
            path, value = v2_key(row["target"]), row["value_si"]
            if not path.startswith(("solver.mobility.electron_lombardi.", "solver.mobility.hole_lombardi.")):
                raise DeckEmitError("E407", detail=f"unsupported interface coefficient {path}")
            _finite(value, path)
            levels = values.setdefault(path, {})
            for pair in active:
                if levels.setdefault((pair, priority), value) != value:
                    raise DeckEmitError("E407", detail=f"conflicting {path} on {pair}")
            _decision(decisions, entry["scope"], entry["target"], path, value,
                      f'{row["parameter"]} ({row["unit_si"]}) on {active}')
    for path, levels in values.items():
        _, _, carrier, key = path.split(".")
        default = solver["mobility"].get(carrier, {}).get(key)
        effective = {levels.get((p, True), levels.get((p, False), default)) for p in selected}
        if len(effective) != 1:
            raise DeckEmitError("E407", detail=f"distinct interface values for {path} require separate laws")
        _set({"solver": solver}, path, effective.pop())


def bind_interfaces(ir, mesh, solver, decisions, report, *, special) -> dict:
    result = {}
    pairs = InterfaceTable(mesh)
    for charge in ir["physics"]["fixed_charges"]:
        scope, target = charge["scope"], charge["target"]
        if "conc_cm3" in charge:
            regions = [r["name"] for r in mesh["regions"] if
                       (scope == "Region" and r["name"] == target) or
                       (scope == "Material" and target.lower() in
                        (r["material"].lower(), r.get("source_material", "").lower()))]
            if not regions:
                raise DeckEmitError("E407", detail=f"fixed-charge scope {scope}={target} has no region")
            result.setdefault("regions", []).extend(
                {"name": name, "fixed_charge_cm3": charge["conc_cm3"]} for name in regions)
        else:
            for first, second in pairs.resolve(charge):
                result.setdefault("interfaces", []).append({
                    "regions": [first["name"], second["name"]], "fixed_charge_cm2": charge["conc_cm2"]})
    selected = set()
    for scope in ir["physics"]["scoped"]:
        if scope["scope"] not in ("MaterialInterface", "RegionInterface") or not any(
                model["model"].lower() == "mobility" for model in scope["models"]):
            continue
        if special or not solver["mobility"]["model"].endswith("_lombardi") or not pairs.qualified:
            raise DeckEmitError("E407", detail="scoped Enormal requires qualified ordinary Lombardi geometry")
        for first, second in pairs.resolve(scope):
            if second["material"] == "Si":
                first, second = second, first
            if first["material"] != "Si" or second["material"] not in ("SiO2", "Nitride", "Si3N4"):
                raise DeckEmitError("E407", detail="scoped Enormal requires a silicon/insulator edge")
            pair = first["name"], second["name"]
            selected.add(pair)
            _decision(decisions, scope["scope"], scope["target"], "solver.mobility.surface.region_pairs",
                      list(pair), f"Enormal on {pairs.edges[tuple(sorted(pair))]} shared edges")
    if selected:
        solver["mobility"].setdefault("surface", {})["region_pairs"] = [list(p) for p in sorted(selected)]
    _bind_parameters(report.get("interface_parameters", ()), pairs, selected, solver, decisions)
    return result
