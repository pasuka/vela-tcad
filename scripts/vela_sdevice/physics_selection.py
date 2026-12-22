"""Translate canonical CMD Physics into material model names and checked mesh bindings."""
from __future__ import annotations

from typing import List

from .mesh_import import map_material

_AVALANCHE_MODELS = {
    "vanoverstraeten": "VanOverstraeten", "okuto": "OkutoCrowell", "okutocrowell": "OkutoCrowell",
    "lackner": "Lackner", "unibo": "UniBo", "unibo2": "UniBo2", "hatakeyama": "Hatakeyama",
}


def active_models_from_ir(ir: dict) -> List[str]:
    """Map C1 ``physics.effective[].key`` entries onto mapping-matrix model names."""
    models: set[str] = set()
    for item in ir.get("physics", {}).get("effective", []):
        key = str(item["key"])
        params = item.get("parameters") or {}
        head, _, tail = key.partition(".")
        if head == "Mobility":
            name = tail
            if name in ("eHighFieldSaturation", "hHighFieldSaturation"):
                name = "HighFieldSaturation"
            models.add(name)
            if name == "Enormal":
                models.add("EnormalDependence")
        elif key == "Recombination.SRH":
            models.add("SRH")
            if params.get("temperature_dependence"):
                models.add("TempDependence")
        elif key == "Recombination.Avalanche":
            raw = str(params.get("model", "VanOverstraeten"))
            models.add(_AVALANCHE_MODELS.get(raw.lower(), raw))
        elif key == "Recombination.Band2Band":
            models.add("Band2BandTunneling")
        elif head in ("Recombination", "EffectiveIntrinsicDensity") and tail:
            models.add(tail)
        else:
            models.add(key)
    return sorted(models)


def model_parameters(physics):
    """Index the parser's canonical model names, retaining each model's options."""
    return {m["key"]: m.get("parameters") or {} for m in physics["effective"]}


def bulk_scopes(physics):
    """Interface and insulator charge terms have their own projection."""
    return [s for s in physics.get("scoped", ()) if s["scope"] in ("Material", "Region")
            and ((s["scope"] == "Region" and physics.get("region_recombination"))
                 or any(m["model"].lower() != "traps" for m in s["models"]))]


def bind_physics(physics, regions):
    """Bind the selected bulk models to the silicon transport regions."""
    scopes = bulk_scopes(physics)
    if not scopes:
        return []
    silicon = [r["name"] for r in regions if r["material"] == "Si"]
    bindings = []
    covered = set()
    regional = any(s["scope"] == "Region" for s in scopes)
    for scope in scopes:
        kind, target = scope["scope"], scope["target"]
        if kind == "Material":
            matches = silicon if map_material(target) == "Si" else []
        else:
            matches = [name for name in silicon if name == target]
            if sum(r["name"] == target for r in regions) != 1:
                matches = []
        if not matches:
            raise ValueError(f"Physics({kind}={target}) does not match silicon transport regions")
        if not regional or kind == "Region":
            covered.update(matches)
        bindings.append({"scope": kind, "target": target, "line": scope["line"], "regions": matches})
    missing = set(silicon) - covered
    if missing:
        raise ValueError("Nonuniform bulk Physics, uncovered silicon regions: " + ", ".join(sorted(missing)))
    return bindings


def apply_intrinsic_density_default(ir, *, slot_phumob):
    """Resolve before material projection. NoFermi alone only modifies the correction."""
    if not slot_phumob:
        return {}
    effective = ir["physics"]["effective"]
    selectors = {entry["key"] for entry in effective
                 if entry["key"].startswith("EffectiveIntrinsicDensity.")}
    if selectors - {"EffectiveIntrinsicDensity.NoFermi"}:
        return {}
    effective.append({
        "key": "EffectiveIntrinsicDensity.BennettWilson",
        "parameters": {},
        "status": "supported",
        "vela": "solver.bandgap_narrowing=bennett_wilson",
    })
    effective.sort(key=lambda entry: entry["key"])
    return {"EffectiveIntrinsicDensity.BennettWilson": "slot_phumob_default"}
