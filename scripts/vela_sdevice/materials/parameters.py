"""PAR lookup, source provenance and representability of regional overrides."""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal
from math import isfinite
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import sentaurus_parameter_ir as pir
import sentaurus_parameter_map as pmap

from ..mesh_import import MATERIAL_MAP

FATAL = "fatal"
#: Message templates (contract C8, docs/sentaurus_sdevice_workflow.md section 4).
TEMPLATES: Dict[str, Tuple[str, str]] = {
    "E303": (FATAL, "Parameter file '{name}' not found"),
    "E403": (FATAL, "Material '{name}' is neither built in nor defined in the parameter file"),
    "E404": (FATAL, "Parameter '{path}' of active model '{model}' cannot be imported ({status})"),
    "E410": (FATAL, "Parameter file '{name}' cannot be parsed: {detail}"),
}


class MaterialsError(Exception):
    """Fail-closed emitter problem carrying the catalogue message id (E303/E403/E404/E410)."""

    def __init__(self, message_id: str, **fields: object) -> None:
        severity, template = TEMPLATES[message_id]
        self.message_id = message_id
        self.severity = severity
        self.fields = fields
        self.message = template.format(**fields)
        super().__init__(f"{message_id}: {self.message}")


@dataclass
class _Param:
    section: str
    raw_name: str
    base_name: str
    variant: Optional[str]
    values: List[Any]
    value_kind: str
    origin: str  # user_region | user_material | user_global | vela_default
    scope_name: Optional[str]
    source: Dict[str, Any]
    formula: Optional[str]
    raw_lexeme: str

    @property
    def key(self) -> Tuple[str, Optional[str]]:
        return (self.base_name, self.variant)


def _sentaurus_names(vela_name: str) -> List[str]:
    names = [k for k, v in MATERIAL_MAP.items() if v == vela_name]
    proper = {"silicon": "Silicon", "si": "Si", "oxide": "Oxide", "sio2": "SiO2"}
    out = [proper.get(n, n) for n in names]
    if vela_name not in out:
        out.append(vela_name)
    return out


def _params_of(block: dict, origin: str) -> List[_Param]:
    formula = pmap._formula_of(block)
    out = []
    for item in block.get("parameters", []):
        if item.get("shadowed_by") is not None:
            continue
        out.append(_Param(
            section=block["section"], raw_name=item["raw_name"],
            base_name=item.get("base_name", item["raw_name"]), variant=item.get("variant"),
            values=list(item.get("values") or []), value_kind=item.get("value_kind", ""),
            origin=origin, scope_name=block["scope"].get("name"), source=dict(item.get("source", {})),
            formula=formula, raw_lexeme=item["raw_lexeme"],
        ))
    return out


def _collect(ir: dict, kind: str, names: Optional[Iterable[str]], origin: str) -> Dict[str, List[_Param]]:
    """Merge active blocks of one scope kind into ``section -> params`` (last definition wins)."""
    wanted = None if names is None else {n.lower() for n in names}
    merged: Dict[str, Dict[Tuple[str, Optional[str]], _Param]] = {}
    for block in pir.active_blocks(ir):
        scope = block["scope"]
        if scope.get("kind") != kind:
            continue
        if wanted is not None and str(scope.get("name", "")).lower() not in wanted:
            continue
        if block.get("variant"):
            continue  # section variants (e.g. `Auger:high`) are not modelled
        target = merged.setdefault(block["section"], {})
        for param in _params_of(block, origin):
            target[param.key] = param
    return {section: list(params.values()) for section, params in merged.items()}


def _merge_layers(layers: Sequence[Dict[str, List[_Param]]]) -> Dict[str, Dict[Tuple[str, Optional[str]], _Param]]:
    """Per-parameter override: earlier layers win over later ones."""
    merged: Dict[str, Dict[Tuple[str, Optional[str]], _Param]] = {}
    for layer in layers:
        for section, params in layer.items():
            target = merged.setdefault(section, {})
            for param in params:
                target.setdefault(param.key, param)
    return merged


def _classify(param: _Param, models: Sequence[str]) -> pmap.Classification:
    return pmap.classify(param.section, param.base_name, param.variant, param.formula, models, param.values)


def _identity(param):
    """Do not collapse different extended-precision inputs through a Python float."""
    literals = pir.parameter_number_lexemes({"value_kind": param.value_kind, "raw_lexeme": param.raw_lexeme})
    exact = tuple(Decimal(x.replace("D", "E").replace("d", "e")) for x in literals)
    return param.raw_name, param.formula, param.value_kind, param.values, exact


class ParameterLibrary:
    """Resolve parameters independently of model equations and solver options."""

    def __init__(self, user, defaults=None):
        self.user = user
        self.defaults = defaults or {"blocks": []}
        self.global_layer = _collect(user, "global", None, "user_global")

    def layers(self, material):
        names = _sentaurus_names(material)
        return (_collect(self.user, "material", names, "user_material"), self.global_layer,
                _collect(self.defaults, "material", names, "vela_default"))

    def merged(self, material):
        return _merge_layers(self.layers(material))

    def region_overrides(self, regions, models, report):
        """Index active Region parameters by exact mesh name. Interfaces are separate laws."""
        by_name = {}
        for region in regions:
            by_name.setdefault(region["name"], []).append(region["material"])
        overrides, interfaces = {}, []
        for block in pir.active_blocks(self.user):
            kind = block["scope"].get("kind")
            if kind in ("global", "material"):
                continue
            name = block["scope"].get("name")
            entry = {"kind": kind, "name": name, "section": block["section"],
                     "line": block.get("source_span", {}).get("line")}
            active = False
            for param in _params_of(block, f"user_{kind}"):
                classification = _classify(param, models)
                if classification.status == pmap.STATUS_INACTIVE:
                    continue
                if (kind in ("material_interface", "region_interface") and not block.get("variant")
                        and param.section == "EnormalDependence" and classification.status == pmap.STATUS_EXACT
                        and classification.entry and classification.entry.target):
                    interfaces.append((kind, name, param, classification.entry.target, classification.status))
                    active = True
                    continue
                if kind != "region" or not regions or block.get("variant"):
                    status = "unsupported_scope"
                elif len(by_name.get(name, ())) != 1:
                    status = "unknown_or_ambiguous_region"
                else:
                    active = True
                    material = by_name[name][0]
                    per_key = overrides.setdefault(material, {}).setdefault((param.section, param.key), {})
                    per_key[name] = param
                    continue
                model = classification.entry.requires_model if classification.entry else None
                raise MaterialsError("E404", path=f"{kind}:{name}.{param.section}.{param.raw_name}",
                                     model=model or pmap.SECTION_MODELS.get(param.section, param.section),
                                     status=status)
            if not active:
                report["ignored_scopes"].append(entry)
        return overrides, interfaces


_REGIONAL_PAIRS = {
    "vanOverstraetendeMan": {"a(low)", "a(high)", "b(low)", "b(high)", "E0"},
    "ConstantMobility": {"mumax", "Exponent"},
    "DopingDependence": {"mumin1", "mumin2", "mu1", "Pc", "Cr", "Cs", "alpha", "beta"},
    "HighFieldDependence": {"vsat0", "beta0"},
    "Scharfetter": {"taumin", "taumax", "Nref", "gamma", "Talpha"},
    "Auger": {"A", "B", "C"},
}


def valid_regional_pair(section, parameter, values):
    if parameter not in _REGIONAL_PAIRS.get(section, ()) or len(values) != 2:
        return False
    if not all(isinstance(v, (float, int)) and isfinite(v) for v in values):
        return False
    if section == "vanOverstraetendeMan":
        if parameter == "E0":
            return values[0] == values[1] and values[0] > 0
        return min(values) >= 0 if parameter.startswith("a(") else min(values) > 0
    if parameter in ("Talpha", "Exponent"):
        return True  # Signed powers are permitted.
    if section == "Auger":
        return True  # Check the combined polynomial at the device temperature.
    if parameter in ("taumin", "mumin1", "mumin2", "mu1", "Pc"):
        return min(values) >= 0
    return min(values) > 0


def apply_region_overrides(material, regions, overrides, merged, report):
    """Keep common inputs on the material and bind varying pairs by mesh name."""
    if not overrides:
        return
    names = [r["name"] for r in regions if r["material"] == material]
    for (section, key), explicit in overrides.items():
        inherited = merged.get(section, {}).get(key)
        first = next(iter(explicit.values()))
        resolved = [(name, explicit.get(name, inherited)) for name in names]
        expected = _identity(first)
        varying = any(p is None or _identity(p) != expected for _, p in resolved)
        sources = []
        for name, param in resolved:
            if varying and (material != "Si" or not inherited or not param
                            or (first.variant and section != "vanOverstraetendeMan")
                            or param.value_kind != "carrier_pair"
                            or (section == "DopingDependence" and param.formula not in (None, "1"))
                            or not valid_regional_pair(section, first.raw_name, param.values)):
                raise MaterialsError("E404", path=f"{material}.{section}.{first.raw_name}",
                                     model=pmap.SECTION_MODELS.get(section, section),
                                     status=f"nonuniform_region_values: {first.scope_name} vs {name}")
            sources.append({"region": name, "origin": param.origin, "source": param.source,
                            **({"values": param.values} if varying else {})})
        if not varying:
            merged.setdefault(section, {})[key] = first
        report.setdefault("region_parameters", []).append({
            "material": material, "section": section, "parameter": first.raw_name,
            "variant": first.variant, "sources": sources,
            **({"regional": True} if varying else {}),
        })
