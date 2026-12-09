"""WP4: pure execution-IR to v2 decks and C4 stage plans.

The emitter neither reads command text nor runs a solver. Input paths in the
runner decks are ASCII basenames staged by the WP5 orchestrator.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import re

from .. import schema_validator as sv
from ..cmd_parser.solve import active_bank_rose_threshold, electron_initialization_stage
from ..cmd_parser.syntax import SourceNumber
from ..resources import resource_root
from .bvmethods import apply_bvmethods_profile

REPO = resource_root()
SCHEMA_ID = "vela.stage_plan.v1"
IMPLICIT_FIELDS = ("ElectrostaticPotential", "eDensity", "hDensity", "DopingConcentration")
AVALANCHE_PROFILES = {
    "element_edge_sg_gss_laux": {
        "impact_ionization": {"current_approximation": "element_edge_sg_gss_laux",
            "source_mapping_mode": "element_vertex_box_measure", "cell_reconstructed_midpoint_density": "bernoulli"},
        "mesh_geometry": {"node_volume_policy": "mixed_voronoi", "require_non_obtuse": True}},
    "legacy_cell_reconstructed": {
        "impact_ionization": {"current_approximation": "cell_reconstructed",
            "source_mapping_mode": "triangle_gss_gradqf_truncated", "cell_reconstructed_midpoint_density": "gss_logistic"},
        "mesh_geometry": {"node_volume_policy": "barycentric", "require_non_obtuse": False}},
}
PN2D_OBTUSE_PROFILE = "element_edge_sg_gss_laux_qualified_obtuse"
AVALANCHE_PROFILES[PN2D_OBTUSE_PROFILE] = {
    "impact_ionization": AVALANCHE_PROFILES["element_edge_sg_gss_laux"]["impact_ionization"],
    "mesh_geometry": {"node_volume_policy": "mixed_voronoi", "require_non_obtuse": False,
                      "edge_coupling_policy": "assembled_delaunay_fallback"},
}
# src/io/VtuWriter.cpp owns the C++ catalogue (the header declares its API).
TDR_FIELDS = (
    "ElectrostaticPotential", "eQuasiFermiPotential", "hQuasiFermiPotential",
    "eDensity", "hDensity", "DopingConcentration", "DonorConcentration",
    "AcceptorConcentration", "SpaceCharge", "ElectricField", "eCurrentDensity",
    "hCurrentDensity", "TotalCurrentDensity", "ConductionCurrentDensity",
    "eMobility", "hMobility", "eVelocity", "hVelocity", "srhRecombination",
    "AugerRecombination", "Band2BandGeneration", "AvalancheGeneration",
    "TotalRecombination", "eAlphaAvalanche", "hAlphaAvalanche", "eIonIntegral",
    "hIonIntegral", "MeanIonIntegral", "BandGap", "BandgapNarrowing",
    "EffectiveBandGap", "ElectronAffinity", "ConductionBandEnergy", "ValenceBandEnergy",
    "EffectiveIntrinsicDensity", "eEffectiveStateDensity", "hEffectiveStateDensity",
    "eEparallel", "hEparallel", "eEnormal", "hEnormal", "eGradQuasiFermi", "hGradQuasiFermi",
)
_SUFFIXES = (
    ("_m2_V_s", "_cm2_V_s"), ("_m6_per_s", "_cm6_per_s"),
    ("_m_per_s", "_cm_per_s"), ("_m_per_V", "_cm_per_V"),
    ("_V_per_m", "_V_per_cm"), ("_m_inv", "_cm_inv"),
    ("_m_s", "_cm_s"), ("_V_m", "_V_per_cm"), ("_m3", "_cm3"), ("_m2", "_cm2"),
)
_OLD_KEYS = {"ni": "ni_cm3", "mun": "mun_cm2_V_s", "mup": "mup_cm2_V_s",
             "donors": "donors_cm3", "acceptors": "acceptors_cm3",
             "contact_radius": "contact_radius_um", "depth_m": "depth_um",
             "surface_recombination_velocity": "surface_recombination_velocity_cm_per_s"}
_MESSAGES = {
    "E401": "Electrode '{name}' has no matching contact in the mesh (contacts: {list})",
    "E406": "Generated deck '{deck}' fails schema validation: {detail}",
    "E407": "Stage chain is inconsistent: {detail}",
    "E408": "Node-volume policy '{policy}' requires a non-obtuse mesh ({n} obtuse elements)",
    "E409": "Sidecar '{file}' is invalid: {detail}",
}


class DeckEmitError(ValueError):
    def __init__(self, message_id: str, **fields: object) -> None:
        self.message_id = message_id
        self.fields = fields
        self.message = _MESSAGES.get(message_id, "{detail}").format(
            **{"detail": message_id, **fields})
        super().__init__(f"{message_id}: {self.message}")


@dataclass(frozen=True)
class EmitOptions:
    exit_on_failure: bool = False
    threads: int | None = None
    plot_final_only: bool = False
    vtu_binary: bool = False
    keep_intermediate: bool = True
    allow_lossy: bool = False
    defer_current_times: bool = False
    pn2d_population: bool = False
    compensated_population: bool = False
    diagnostics: tuple[str, ...] = ()
    pn2d_obtuse_qualification: str | None = None


@dataclass
class StagePlanResult:
    stage_plan: dict
    decks: list[dict]
    decisions: list[dict]
    # Regeneration preserves save/load snapshots, controls and sidecar decisions
    # when an earlier stage stops before its goal. These are not part of C4.
    _context: dict = field(default_factory=dict, repr=False)


def v2_key(path: str) -> str:
    if path.startswith("solver.band_to_band."):
        return path
    parts = path.split(".")
    key = parts[-1]
    if key in _OLD_KEYS:
        key = _OLD_KEYS[key]
    else:
        for old, new in _SUFFIXES:
            if key.endswith(old):
                key = key[:-len(old)] + new
                break
    return ".".join(parts[:-1] + [key])


def _set(doc: dict, path: str, value: object) -> None:
    keys = path.split(".")
    for key in keys[:-1]:
        if key in doc and not isinstance(doc[key], dict):
            raise DeckEmitError("E407", detail=f"conflicting parameter path {path}")
        doc = doc.setdefault(key, {})
    doc[keys[-1]] = deepcopy(value)


def _finite(value: object, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value):
        raise DeckEmitError("E407", detail=f"{label} must be a finite number")
    return value if isinstance(value, SourceNumber) else float(value)


_SLOT_IDVD_PROFILE = "slot_population_phumob_fixed_bias_v1"


def _slot_idvd_coefficients(report, temperature):
    """Resolve authoritative PAR operands in the units of the emitted deck."""
    result, auger = {}, {}
    for row in report["solver_parameters"]:
        path = v2_key(row["target"])
        literal = row.get("decimal_par")
        if literal is None or not path.startswith((
                "solver.mobility.", "solver.impact_ionization.", "solver.bandgap_narrowing.",
                "solver.srh_doping_dependence.", "solver.auger_")):
            continue
        value = Decimal(literal)
        if row["section"] == "PhuMob" and row["parameter"] == "alpha1_g_k":
            path = path.removesuffix(" = -source")
            value = -value
        if row["section"] == "Auger" and row["parameter"] in ("A", "B", "C"):
            auger.setdefault((row["material"], path), {})[row["parameter"]] = value
            continue
        result[path.removeprefix("solver.")] = value
        if row["section"] == "Scharfetter" and row["parameter"] == "taumax":
            result["tau_n_s" if row["carrier"] == "electron" else "tau_p_s"] = value
    with localcontext() as context:
        context.prec = 50
        ratio = _decimal(temperature) / Decimal(300)
        for (_, path), parts in auger.items():
            result[path.removeprefix("solver.")] = parts["A"] + ratio * (parts["B"] + ratio * parts["C"])
    return {key: str(value) for key, value in result.items()}


def _decimal(value: float) -> Decimal:
    if isinstance(value, SourceNumber):
        return Decimal(value.literal)
    if isinstance(value, int):
        return Decimal(value)
    return Decimal.from_float(value)


def _voltage_steps(v0, v1, controls, intervals, wide):
    # The runner's nominal step adds regular mandatory landings. In a CMD
    # ramp, MaxStep limits adaptive trials and only a full-range interval
    # request defines a regular landing grid.
    if not wide:
        span = v1 - v0
        delta = abs(span)
        return (span / intervals if intervals else span,
                *(delta * controls[key] for key in ("initial_step", "min_step", "max_step")),
                1.0 / controls["decrement"])
    with localcontext() as context:
        context.prec = 80
        span = _decimal(v1) - _decimal(v0)
        nominal = span / intervals if intervals else span
        absolute = [abs(span) * _decimal(controls[key]) for key in ("initial_step", "min_step", "max_step")]
        return tuple(SourceNumber(str(value)) for value in (
            nominal, *absolute, Decimal(1) / _decimal(controls["decrement"])))


def _basename(value: str, label: str) -> str:
    if not re.fullmatch(r"[A-Za-z0-9._-]+", value) or value in (".", ".."):
        raise DeckEmitError("E407", detail=f"{label} must be an ASCII basename")
    return value


def _ordered_times(values, wide):
    if wide:
        unique = {_decimal(_finite(value, "Time")): value for value in values}
        return [unique[key] for key in sorted(unique)]
    return sorted(set(_finite(value, "Time") for value in values))


def expand_times(spec: dict | None, *, wide: bool = False) -> list[float]:
    """Expand a C1 Time list/range with exact declared endpoints."""
    if spec is None:
        return []
    if "list" in spec:
        values = spec["list"]
    else:
        a, b = spec["range"]
        count = spec["intervals"]
        start, end = (_decimal(a), _decimal(b)) if wide else (a, b)
        if isinstance(count, bool) or not isinstance(count, int) or count < 1 or start > end:
            raise DeckEmitError("E407", detail="invalid Time range or interval count")
        with localcontext() as context:
            context.prec = 80
            interior = [start + (end - start) * i / count for i in range(1, count)]
        values = [a, *(SourceNumber(str(value)) for value in interior), b] if wide else [a, *interior, b]
    result = _ordered_times(values, wide)
    if not result or (wide and (_decimal(result[0]) < 0 or _decimal(result[-1]) > 1)) or (
            not wide and (result[0] < 0 or result[-1] > 1)):
        raise DeckEmitError("E407", detail="Time points must lie in [0,1]")
    return result


def _bias(v0: float, v1: float, t: float, *, wide: bool = False) -> float:
    if wide:
        with localcontext() as context:
            context.prec = 80
            start, end, position = _decimal(v0), _decimal(v1), _decimal(t)
            if position == 0:
                return v0
            if position == 1:
                return v1
            return SourceNumber(str(start + position * (end - start)))
    return v0 if t == 0 else v1 if t == 1 else v0 + t * (v1 - v0)


def _decision(decisions: list, keyword: str, value: object, key: str | None,
              mapped: object, note: str, message_id: str | None = None,
              stage: int | None = None) -> None:
    entry = {"keyword": keyword, "value": deepcopy(value), "vela_key": key,
             "vela_value": deepcopy(mapped), "note": note}
    if message_id:
        entry["message_id"] = message_id
    if stage is not None:
        entry["stage"] = stage
    decisions.append(entry)


def _reference_phi(report: dict) -> float:
    # All inputs come from WP3's evaluated report; no C++ built-in values.
    row = next((r for r in report["materials"] if r["name"] == "Si"), None)
    if row is None or not row.get("derivation"):
        raise DeckEmitError("E407", detail="WorkFunction requires the WP3 Si derivation")
    derivation = row["derivation"]
    chi = next((p["values"][0] for p in row["parameters"]
                if p["section"] == "Bandgap" and p["parameter"] == "Chi0"), None)
    if chi is None:
        raise DeckEmitError("E407", detail="WP3 report is missing Silicon Bandgap.Chi0")
    nc_nv = (derivation["electron_dos_mass_ratio"] / derivation["hole_dos_mass_ratio"]) ** 1.5
    # T-2022.03 native gate controls use the zero-temperature reference gap,
    # while the DOS ratio is evaluated at the simulation temperature. This
    # contact reference is separate from the physical C3 gap and intrinsic ni.
    return float(chi) + derivation["Eg_0_eV"] / 2 + derivation["kT_eV"] / 2 * math.log(nc_nv)


def _physics(ir: dict, report: dict, decisions: list) -> dict:
    deck = {"solver": {"mobility": {"model": "constant", "doping_concentration_basis": "total_impurity"}, "recombination": [],
                       "impact_ionization": {"model": "none"}}}
    solver = deck["solver"]
    # Ordinary SDevice Ohmic electrodes pin both carrier quasi-Fermi levels
    # to the applied voltage, including the minority carrier at high bias.
    solver["contact_boundary_minority_electron_relaxation"] = False
    suffixes = set()
    for model in ir["physics"]["effective"]:
        if model["status"] == "unsupported":
            raise DeckEmitError(model.get("finding_id", "E106"), detail=model["key"])
        mapping = model.get("vela")
        if model["status"] != "supported" or not mapping:
            _decision(decisions, model["key"], model["parameters"], None, None, "Metadata only")
            continue
        for operation in mapping.split(";"):
            operation = operation.strip()
            match = re.fullmatch(r"(solver\.[A-Za-z0-9_.]+)(\+=|=)([^=]+)", operation)
            if not match:
                raise DeckEmitError("E407", detail=f"unsupported Physics mapping {operation}")
            path, op, raw = match.groups()
            value = {"true": True, "false": False}.get(raw, raw)
            if path == "solver.mobility.model" and op == "+=":
                suffixes.add(raw)
            elif path == "solver.recombination" and op == "+=":
                if raw not in solver["recombination"]:
                    solver["recombination"].append(raw)
            elif path == "solver.bandgap_narrowing":
                _set(deck, path + ".model", value)
            elif path == "solver.srh_doping_dependence":
                _set(deck, path + ".enabled", value)
            else:
                _set(deck, path, value)
    solver["mobility"]["model"] += "".join(s for s in ("_field", "_lombardi") if s in suffixes)
    # SDevice's Fermi correction belongs to the intrinsic-density law, not
    # to carrier-statistics selection. Explicit NoFermi overrides the default
    # without disabling Fermi populations, regardless of statement order.
    bgn = solver.get("bandgap_narrowing", {})
    if bgn.get("model") in ("old_slotboom", "bennett_wilson"):
        correction = (solver.get("carrier_statistics", {}).get("model") == "fermi_dirac")
        # Keep the qualified Boltzmann deck encoding unchanged. The C++ default
        # is false; explicit NoFermi remains explicit, including with Fermi.
        if correction:
            bgn.setdefault("fermi_statistics_correction", True)
        _decision(decisions, "EffectiveIntrinsicDensity.FermiCorrection",
                  "Fermi + OldSlotboom; explicit NoFermi overrides"
                  if bgn["model"] == "old_slotboom" else "Fermi + BennettWilson; explicit NoFermi overrides",
                  "solver.bandgap_narrowing.fermi_statistics_correction",
                  bgn.get("fermi_statistics_correction", False),
                  "SDevice intrinsic-density correction; material dEg0 remains folded in ni")
    if "_field" in suffixes:
        solver["mobility"].setdefault("high_field_driving_force", "quasi_fermi_gradient")
    if solver["impact_ionization"]["model"] != "none":
        avalanche = solver["impact_ionization"]
        avalanche.setdefault("driving_force", "quasi_fermi_gradient")
        avalanche.update(generation="current_density", current_approximation="density_gradient")
        _decision(decisions, "Avalanche", "SDevice drift-diffusion defaults",
                  "solver.impact_ionization", avalanche,
                  "Current-density source with explicit driving force; generic SG edge support")
    values = {}
    for row in report["solver_parameters"]:
        if row.get("status") == "approximated" and not report.get("allow_lossy"):
            raise DeckEmitError("E407", detail="lossy materials report is not authorized")
        path = v2_key(row["target"])
        value = row["value_si"] if path.startswith("solver.band_to_band.") else row["value_par"]
        if row["section"] == "PhuMob" and row["parameter"] == "alpha1_g_k":
            path = path.removesuffix(" = -source")
            value = -value
        if row["target"] in ("solver.auger_cn_m6_per_s", "solver.auger_cp_m6_per_s"):
            # Older reports include the raw A/B/C rows as well as the combined row.
            if row["parameter"] != "A+B(T/300)+C(T/300)^2":
                continue
            value = row["value_si"] * 1e12
        _finite(value, path)
        if path in values and values[path] != value:
            raise DeckEmitError("E407", detail=f"material-dependent {path} cannot use a global solver value")
        values[path] = value
        _set(deck, path, value)
        if row["section"] == "Scharfetter" and row["parameter"] == "taumax":
            _set(deck, "solver.tau_n_s" if row["carrier"] == "electron" else "solver.tau_p_s", value)
    # A parameter declaration does not activate a Physics option. The C++
    # schema otherwise enables doping dependence whenever this object exists.
    if "srh_doping_dependence" in solver:
        solver["srh_doping_dependence"].setdefault("enabled", False)
    if report.get("slot_idvd_population_coordinates"):
        solver["state_variables"] = "potential_density"
        solver["coupled_operator"] = "legacy"
        solver["primary_variable_coordinates"] = "physical"
        solver["carrier_statistics"].update(model="fermi_dirac_joyce_dixon", transport="effective_band_sg")
        solver["normalization"] = {"reference_concentration_cm3": "auto"}
        solver["auger_excess_product"] = "generalized_fermi"
        solver["recombination_materials"] = ["Si"]
        solver["recombination_volume_policy"] = "material_local_box"
        solver["population_stopping_rule"] = "native_approx"
        solver["population_update"] = {"protection": "local_nonpositive"}
        solver["contact_preprojection"] = True
        solver["contact_boundary_reconstruction"] = "legacy_node_local"
        _decision(decisions, "SLOT IdVd Ohmic contacts", "local signed doping",
                  "solver.contact_boundary_reconstruction", "legacy_node_local",
                  "Preserve the local doping polarity on mixed source/body and gate contacts")
        for key, literal in _slot_idvd_coefficients(report, ir["physics"]["temperature_K"] or 300).items():
            _set(deck, "solver." + key, SourceNumber(literal))
        _decision(decisions, "Fermi", True, "solver.carrier_statistics.model",
                  "fermi_dirac_joyce_dixon", "Use the verified SLOT Fermi approximation")
        _decision(decisions, "SLOT IdVd", "ExtendedPrecision with Fermi and PhuMob",
                  "solver.state_variables", "potential_density",
                  "Use Unit-scaled populations and effective-band SG")
    solver["temperature_K"] = ir["physics"]["temperature_K"] or 300.0
    if report.get("temperature_K") != solver["temperature_K"]:
        raise DeckEmitError("E407", detail="IR and materials temperatures differ")
    # OldSlotboom dEg0 is already in the material ni; retain only the doping law here.
    return solver


def _contacts(ir: dict, mesh: dict, report: dict, decisions: list) -> tuple[list, list]:
    names = [c["name"] for c in mesh["contacts"]]
    contacts, electrodes = [], []
    for electrode in ir["electrodes"]:
        name, attr = electrode["name"], electrode["attributes"]
        if name not in names:
            raise DeckEmitError("E401", name=name, list=", ".join(names))
        contact = {"name": name, "bias": _finite(electrode["voltage_V"], name), "type": "ohmic"}
        planned = {"name": name, "contact": name, "initial_voltage_V": contact["bias"]}
        schottky = attr.get("schottky", False)
        if schottky:
            contact.update(type="schottky", emission_model="thermionic_robin")
            if "barrier_V" in attr:
                contact["barrier_eV"] = attr["barrier_V"]
            for carrier, short, default in (("electron", "e", 2.573e6), ("hole", "h", 1.93e6)):
                key = short + "_rec_velocity_cm_s"
                velocity = attr.get(key, default)
                if _finite(velocity, key) <= 0:
                    raise DeckEmitError("E407", detail=f"{name}: {key} must be positive")
                contact[carrier + "_surface_recombination_velocity_cm_per_s"] = velocity
            if "e_rec_velocity_cm_s" not in attr or "h_rec_velocity_cm_s" not in attr:
                _decision(decisions, "Schottky", name, "contacts", contact,
                          "Manual Table 206 default recombination velocities", "W209")
        elif any(k in attr for k in ("barrier_V", "workfunction_eV", "material")):
            contact["type"] = "metal_gate"
        if not schottky and "barrier_V" in attr:
            contact["work_function_eV"] = attr["barrier_V"]
        if "workfunction_eV" in attr or "material" in attr:
            if "workfunction_eV" in attr:
                workfunction = attr["workfunction_eV"]
            else:
                row = next((r for r in report["electrodes"] if r["material"] == attr["material"]), None)
                if row is None:
                    raise DeckEmitError("E407", detail=f"missing electrode material {attr['material']}")
                workfunction = row["work_function_eV"]
            if "barrier_V" in attr:
                raise DeckEmitError("E407", detail=f"{name}: Barrier and WorkFunction are mutually exclusive")
            contact["work_function_eV"] = workfunction if schottky else (
                workfunction - _reference_phi(report))
        if schottky and not any(k in contact for k in ("barrier_eV", "work_function_eV")):
            raise DeckEmitError("E407", detail=f"Schottky contact {name} has no barrier or WorkFunction")
        if "resist_ohm_um" in attr:
            resistance = _finite(attr["resist_ohm_um"], "Resist")
            if resistance < 0:
                raise DeckEmitError("E407", detail="Resist must be non-negative")
            planned["series_resistance_ohm_um"] = resistance
        contacts.append(contact)
        electrodes.append(planned)
    return contacts, electrodes


def _charges(ir: dict, mesh: dict) -> dict:
    result = {}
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
            pair = target.split("/")
            if len(pair) != 2:
                raise DeckEmitError("E407", detail="interface fixed charge requires an A/B pair")
            if scope == "RegionInterface":
                if pair[0] == pair[1] or any(name not in {r["name"] for r in mesh["regions"]} for name in pair):
                    raise DeckEmitError("E407", detail=f"fixed-charge interface {target} has no region pair")
                pairs = [pair]
            else:
                aliases = {"silicon": "Si", "oxide": "SiO2", "nitride": "Si3N4"}
                pair = [aliases.get(v.lower(), v) for v in pair]
                left = [r["name"] for r in mesh["regions"] if r["material"] == pair[0]]
                right = [r["name"] for r in mesh["regions"] if r["material"] == pair[1]]
                pairs = [[a, b] for a in left for b in right if a != b]
                if not pairs:
                    raise DeckEmitError("E407", detail=f"fixed-charge interface {target} has no region pair")
            result.setdefault("interfaces", []).extend(
                {"regions": regions, "fixed_charge_cm2": charge["conc_cm2"]} for regions in pairs)
    return result


def _merge(dst: dict, src: dict, prefix: str, overridden: list, decisions: list, index: int) -> None:
    for key, value in src.items():
        path = f"{prefix}.{key}" if prefix else key
        if isinstance(value, dict):
            if not isinstance(dst.get(key), dict):
                dst[key] = {}
            _merge(dst[key], value, path, overridden, decisions, index)
        else:
            dst[key] = deepcopy(value)
            overridden.append(path)
            _decision(decisions, "sidecar", value, path, value, "Sidecar override", "W207", index)


def _validate_result(result: StagePlanResult) -> None:
    try:
        bound_slot = result._context.get("slot_context") is not None
        if len(result.stage_plan["stages"]) != len(result.decks):
            raise ValueError("stage/deck counts differ")
        sv.validate(sv.load_schema(REPO / "schemas/vela.stage_plan.v1.schema.json"), result.stage_plan)
        schema = sv.load_schema(REPO / "configs/schema/vela-simulation.schema.json")
        for stage, deck in zip(result.stage_plan["stages"], result.decks):
            sv.validate(schema, deck)
            solver = deck["solver"]
            if (result._context.get("report", {}).get("slot_idvd_population_coordinates") or
                    solver.get("extended80_stage_profile") == _SLOT_IDVD_PROFILE):
                if solver.get("contact_boundary_reconstruction") != "legacy_node_local":
                    raise ValueError(f"SLOT IdVd stage {stage['index']} requires legacy_node_local Ohmic reconstruction")
            def check(node: object, prefix: str = "") -> None:
                if isinstance(node, dict):
                    for key, value in node.items():
                        path = f"{prefix}.{key}" if prefix else key
                        if not bound_slot and (key == "scaling" or v2_key(path) != path):
                            raise ValueError(f"legacy v1 key {path}")
                        check(value, path)
                elif isinstance(node, list):
                    for value in node:
                        check(value, prefix)
                elif isinstance(node, float) and not math.isfinite(node):
                    raise ValueError(f"non-finite value at {prefix}")
            check(deck)
    except (sv.SchemaError, sv.ValidationError, ValueError) as error:
        raise DeckEmitError("E406", deck="stage_plan/decks", detail=str(error)) from error


def emit_stage_plan(ir: dict, *, mesh_qualification: dict, materials_report: dict,
                    work_dir: str, cmd_basename: str, cmd_sha256: str,
                    options: EmitOptions | None = None, sidecar: dict | None = None,
                    slot_context: dict | None = None) -> StagePlanResult:
    """Generate a deterministic C4 plan and runner decks without mutating inputs."""
    try:
        return _emit(ir, mesh_qualification, materials_report, work_dir, cmd_basename,
                     cmd_sha256, options or EmitOptions(), sidecar, {}, slot_context=slot_context)
    except DeckEmitError:
        raise
    except (KeyError, TypeError, IndexError, ValueError, OverflowError) as error:
        raise DeckEmitError("E407", detail=f"malformed emitter input: {error}") from error


def _apply_avalanche_profile(deck, profile, math_cfg):
    bundle = AVALANCHE_PROFILES[profile]
    deck["solver"]["impact_ionization"].update(
        bundle["impact_ionization"], quasi_fermi_gradient_discretization="cell_gradient",
        contact_electric_field_fallback=True,
        source_jacobian="local_ad" if math_cfg["aval_derivatives"] else "frozen")
    deck["mesh_geometry"].update(bundle["mesh_geometry"])
    return bundle


def _emit(ir: dict, mesh: dict, report: dict, work_dir: str, cmd_name: str, sha: str,
          options: EmitOptions, sidecar: dict | None, rebases: dict,
          current_starts: dict | None = None, saved_voltages: dict | None = None,
          slot_context: dict | None = None) -> StagePlanResult:
    current_starts = current_starts or {}
    saved_voltages = saved_voltages or {}
    slot_idvd_population = report.get("slot_idvd_population_coordinates", False)
    slot_profile = (slot_context.get("stage_profile", "slot_population_bvds_v1") if slot_context
                    else _SLOT_IDVD_PROFILE if slot_idvd_population else None)
    fixed_slot_bias = slot_profile in ("slot_population_fixed_bias_v1", _SLOT_IDVD_PROFILE)
    if not ir["verdict"]["accepted"]:
        raise DeckEmitError(ir["verdict"]["fatal_ids"][0], detail="rejected execution IR")
    if options.compensated_population and not options.pn2d_population:
        raise DeckEmitError("E407", detail="compensated population requires the PN2D population path")
    try:
        sv.validate(sv.load_schema(REPO / "schemas/vela.sentaurus_execution_ir.v2.schema.json"), ir)
        sv.validate(sv.load_schema(REPO / "schemas/vela.mesh_qualification.v1.schema.json"), mesh)
    except (sv.SchemaError, sv.ValidationError) as error:
        raise DeckEmitError("E407", detail=str(error)) from error
    if sha != ir["source"]["sha256"]:
        raise DeckEmitError("E407", detail="cmd SHA256 differs from execution IR")
    if report.get("schema") != "vela.sdevice_materials_report.v1" or report.get("blocking"):
        raise DeckEmitError("E407", detail="invalid or blocking materials report")
    if report.get("lossy") and not options.allow_lossy:
        raise DeckEmitError("E407", detail="lossy materials require allow_lossy")
    _basename(work_dir, "work_dir")
    if mesh["dimension"] != 2 or not all(mesh["qualification"][k]
            for k in ("two_dimensional", "triangles_only", "coordinates_plausible")):
        raise DeckEmitError("E407", detail="a 2-D triangle mesh is required")
    if sidecar is not None:
        try:
            sv.validate(sv.load_schema(REPO / "schemas/vela.sdevice_sidecar.v1.schema.json"), sidecar)
        except (sv.SchemaError, sv.ValidationError) as error:
            raise DeckEmitError("E409", file="sidecar", detail=str(error)) from error
        protected = {"tau_n_s", "tau_p_s", "auger_cn_cm6_per_s", "auger_cp_cm6_per_s",
                     "srh_doping_dependence", "hole_quantum_potential", "arithmetic_precision",
                     "grad_qf_contact_field", "require_end_to_end_precision",
                     "auger_density_dependence"}
        if protected.intersection(sidecar.get("solver", {})):
            raise DeckEmitError("E409", file="sidecar", detail="physical parameters and arithmetic precision belong to the cmd/par")
    decisions = []
    if slot_context:
        reference = slot_context["reference"]
        solver = deepcopy(reference["solver"])
        solver.pop("arithmetic_precision", None)
        solver.pop("require_end_to_end_precision", None)
    else:
        solver = _physics(ir, report, decisions)
    if "grad_qf_contact_field" in ir["math"]:
        solver["grad_qf_contact_field"] = ir["math"]["grad_qf_contact_field"]
    solver_overrides = (sidecar or {}).get("solver", {})
    box_masetti = (sidecar or {}).get("high_field_gradient_discretization") == "element_box_vertex"
    if box_masetti and (
        solver["mobility"]["model"] != "masetti_field"
        or solver_overrides.get("mobility", {}).get("edge_averaging") != "element_box"
    ):
        raise DeckEmitError("E409", file="sidecar", detail="element_box_vertex requires CMD/PAR Masetti high-field mobility and element_box edge averaging")
    if solver_overrides.get("mobility", {}).get("contact_electric_field_fallback"):
        mobility = solver["mobility"]
        if "_field" not in mobility["model"] or mobility.get("high_field_driving_force") != "quasi_fermi_gradient":
            raise DeckEmitError("E409", file="sidecar", detail="contact field substitution requires active high-field GradQF mobility")
    stage_reltols = (sidecar or {}).get("stage_newton_reltol", {})
    stage_vtk_biases = (sidecar or {}).get("stage_vtk_bias_points", {})
    reserved_sidecar_keys = {
        "schema", "description", "apply_to", "stage_newton_reltol", "stage_vtk_bias_points",
        "avalanche_current_support_profile", "high_field_gradient_discretization",
        "bvmethods_operator_profile", "sentaurus_step_control",
    }
    dg_controls = solver_overrides.get("electron_quantum_potential")
    srh_quantum_band_edge = solver_overrides.get("srh_density_coupling") == "quantum_band_edge"
    if srh_quantum_band_edge and not solver.get("electron_quantum_potential", {}).get("enabled", False):
        raise DeckEmitError("E409", file="sidecar", detail="quantum_band_edge SRH requires CMD Physics eQuantumPotential")
    if dg_controls is not None and not solver.get("electron_quantum_potential", {}).get("enabled", False):
        raise DeckEmitError("E409", file="sidecar", detail="density-gradient controls require CMD Physics eQuantumPotential")
    if (dg_controls and any(key.startswith("sentaurus_interface_") for key in dg_controls)
            and (dg_controls.get("global_discretization") != "sentaurus_box"
                 or not dg_controls.get("include_insulators"))):
        raise DeckEmitError("E409", file="sidecar", detail="DG interface traces require sentaurus_box with include_insulators=true")
    if dg_controls and dg_controls.get("coupling_mode") == "monolithic_box":
        if dg_controls.get("global_discretization") != "sentaurus_box" or dg_controls.get("include_insulators") is not True:
            raise DeckEmitError("E409", file="sidecar", detail="monolithic DG requires the global fitted box")
        if (solver_overrides.get("state_variables") == "potential_density" and
                (solver_overrides.get("primary_variable_coordinates") != "unit"
                 or solver_overrides.get("quasi_fermi_reference", "none") != "none"
                 or solver_overrides.get("quasi_fermi_update_limit_V", 0.0) != 0.0)):
            raise DeckEmitError("E409", file="sidecar", detail="monolithic DG population coordinates require Unit scaling without QF controls")
    if "arithmetic_precision" in ir["math"]:
        solver["arithmetic_precision"] = ir["math"]["arithmetic_precision"]
        if solver["arithmetic_precision"] == "extended80" and not options.pn2d_population:
            solver["require_end_to_end_precision"] = True
    interface_parallel_hfs = (
        solver["mobility"].get("high_field_driving_force") == "electric_field_parallel_to_interface"
    )
    interface_reference = ir["math"].get("grad_qf_interface_hfs_reference_cm3", {})
    if any(interface_reference.values()) and not interface_parallel_hfs:
        raise DeckEmitError("E106", detail="GradQuasiFermi interpolation to the interface electric field")
    if interface_reference:
        _decision(decisions, "RefDens_*GradQuasiFermi_EparallelToInterface",
                  interface_reference, None, None,
                  "This interpolation applies to GradQuasiFermi high-field mobility")
    if interface_parallel_hfs:
        mobility = solver["mobility"]
        if (mobility["model"] != "phumob_field_lombardi"
                or solver["temperature_K"] != 300
                or not {"Si", "SiO2"}.issubset(mesh["materials"])
                or solver.get("arithmetic_precision", "double") != "double"
                or solver.get("electron_quantum_potential", {}).get("enabled", False)):
            raise DeckEmitError("E407", detail="EparallelToInterface requires 300 K classical Si/SiO2 PhuMob/Enormal")
        mobility.update(edge_averaging="element_box_phumob",
                        high_field_gradient_discretization="element_vertex_partial_layer",
                        jacobian_field_derivatives=True,
                        surface={"discretization": "element_distance_gradient"})
        solver.setdefault("region_resolved_interface_assembly", {})["transport_edge_geometry"] = "element_box"
        avalanche = solver["impact_ionization"]
        if avalanche["model"] != "none":
            if (avalanche["model"] != "van_overstraeten"
                    or avalanche["driving_force"] != "quasi_fermi_gradient"):
                raise DeckEmitError("E407", detail="EparallelToInterface element transport supports VanOverstraeten GradQuasiFermi avalanche")
            avalanche.update(current_approximation="phumob_element_sg_best_vertex",
                             quasi_fermi_gradient_discretization="cell_gradient",
                             source_jacobian="local_ad", source_mapping_mode="element_vertex_box_measure")
        _decision(decisions, "EparallelToInterface", "nearest Si/SiO2 interface",
                  "solver.mobility.high_field_driving_force", mobility["high_field_driving_force"],
                  "Use the electric field tangent to the interface in the element mobility calculation")
    contacts, electrodes = _contacts(ir, mesh, report, decisions)
    if mesh["angles"]["obtuse_element_count"]:
        _decision(decisions, "mesh.angles", mesh["angles"], "mesh_geometry.node_volume_policy",
                  "barycentric", "Imported obtuse elements retained with barycentric volumes")
    fields = [f["data_name"] + ("/Vector" if f["component"] == "vector" else "")
              for f in ir["plot"]["fields"] if f["data_name"] is not None]
    if not ir["plot"]["explicit"]:
        added = [name for name in IMPLICIT_FIELDS if name not in fields]
        fields.extend(added)
        _decision(decisions, "PlotExplicit", False, "sweep.vtk_fields", added,
                  "Implicit plot fields appended", "W203")
    fields = list(dict.fromkeys(fields))
    math_cfg = ir["math"]
    series_contacts = {e["name"] for e in electrodes if e.get("series_resistance_ohm_um", 0) > 0}
    source_stages = ir["stages"]
    area_factor = ir["physics"].get("area_factor", 1.0)
    if area_factor != 1.0:
        if (mesh.get("dimension") != 2 or series_contacts or math_cfg["break_criteria"]
                or any(stage.get("current_mode_contacts") or "current_A_per_um" in (stage.get("goal") or {})
                       for stage in source_stages)):
            raise DeckEmitError("E407", detail="AreaFactor requires 2-D voltage control without a series resistor or current stop")
        _decision(decisions, "AreaFactor", area_factor, "outputs.area_factor", area_factor,
                  "Convert terminal PLT currents from A/um to A using the specified width in micrometers")
    voltage_sweeps = [stage for stage in source_stages if stage["kind"] == "sweep"]
    coupled_dd = {"Poisson", "Electron", "Hole"}
    electron_initialization = electron_initialization_stage(source_stages, ir["electrodes"])
    classical_voltage_stages = bool(voltage_sweeps) and all(
        not stage.get("current_mode_contacts")
        and ((stage["kind"] == "initial" and set(stage["equations"]) in ({"Poisson"}, coupled_dd))
             or (stage["kind"] == "sweep" and "voltage_V" in stage.get("goal", {})
                 and set(stage["equations"]) == coupled_dd))
        for stage in source_stages
    )
    bvmethods_strategy = (
        not slot_context and sidecar is None
        and classical_voltage_stages
        and math_cfg["aval_derivatives"]
        and not math_cfg.get("aval_postprocessing")
        and solver.get("carrier_statistics", {}).get("model") == "fermi_dirac"
        and solver.get("arithmetic_precision", "double") == "double"
        and solver["mobility"]["model"] == "masetti_field_lombardi"
        and solver["mobility"].get("high_field_driving_force") == "quasi_fermi_gradient"
        and solver["impact_ionization"].get("model") == "van_overstraeten"
        and solver["impact_ionization"].get("driving_force") == "quasi_fermi_gradient"
        and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
        and solver.get("band_to_band", {}).get("model", "none") == "none"
        and solver["temperature_K"] == 300
        and solver["recombination"] == ["srh"]
        and "Si" in mesh["materials"] and "SiO2" in mesh["materials"]
        and len(series_contacts) == 1
        and all(stage["goal"]["contact"] in series_contacts for stage in voltage_sweeps)
        and not math_cfg.get("compute_ionization_integrals")
    )
    population_strategy = None
    classical_igbt = (
        not slot_context and not options.pn2d_population
        and interface_parallel_hfs
        and solver.get("band_to_band", {}).get("model", "none") == "none"
        and solver.get("carrier_statistics", {}).get("model", "boltzmann") == "boltzmann"
        and sorted(c["type"] for c in contacts) == ["metal_gate", "ohmic", "ohmic"]
    )
    split_electron_initialization = (
        classical_igbt and electron_initialization is not None
        and solver["impact_ionization"]["model"] == "none"
    )
    igbt_breakdown = (
        classical_igbt and classical_voltage_stages and len(series_contacts) == 1
        and all(stage["goal"]["contact"] in series_contacts for stage in voltage_sweeps)
        and all(contact["type"] == "ohmic" for contact in contacts if contact["name"] in series_contacts)
        and solver["impact_ionization"]["model"] == "van_overstraeten"
        and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
        and math_cfg["aval_derivatives"] and not math_cfg.get("aval_postprocessing")
        and not math_cfg.get("compute_ionization_integrals")
        and len(math_cfg["break_criteria"]) == 1
        and math_cfg["break_criteria"][0]["contact"] in series_contacts
        and math_cfg["break_criteria"][0].get("abs_val_A_per_um") is not None
    )
    if (electron_initialization is not None and not split_electron_initialization
            and active_bank_rose_threshold(electron_initialization, math_cfg) is not None):
        raise DeckEmitError("E120", detail="The independent Poisson+Electron initialization requires "
                            "classical Boltzmann Si/SiO2 interface-parallel PhuMob without avalanche or BTBT")
    if split_electron_initialization or igbt_breakdown:
        solver["contact_boundary_reconstruction"] = "legacy_node_local"
        _decision(decisions, "Ohmic contacts", "local signed doping",
                  "solver.contact_boundary_reconstruction", "legacy_node_local",
                  "Preserve the local neutrality condition across mixed-polarity contacts")
        if solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom":
            silicon = next(row for row in report["materials"] if row["name"] == "Si")
            bandgap = {row["parameter"]: float(row["values"][0]) for row in silicon["parameters"]
                       if row["section"] == "Bandgap" and row["parameter"] in ("Chi0", "Eg0")}
            affinity = bandgap["Chi0"] + 0.5 * (
                bandgap["Eg0"] - silicon["derivation"]["Eg_T_eV"])
            solver["bandgap_narrowing"]["sentaurus_sg_affinity_eV"] = affinity
            _decision(decisions, "OldSlotboom", "temperature-adjusted Silicon Bandgap.Chi0",
                      "solver.bandgap_narrowing.sentaurus_sg_affinity_eV", affinity,
                      "Use separate band offsets in the classical SG flux")
    if igbt_breakdown:
        solver["impact_ionization"].update(sg_bernoulli_reference_density_cm3="material_ni",
                                          sg_vertex_reference_length_um=1.0)
    if (not slot_context and set(mesh["materials"]) == {"Si"}
            and solver.get("arithmetic_precision", "double") == "double"
            and solver["impact_ionization"]["model"] == "none"
            and not solver.get("electron_quantum_potential", {}).get("enabled", False)
            and math_cfg["rel_err_control"]
            and classical_voltage_stages and not series_contacts):
        contact_types = sorted(c["type"] for c in contacts)
        statistics = solver.get("carrier_statistics", {}).get("model", "boltzmann")
        srh_doping = solver.get("srh_doping_dependence", {}).get("enabled", False)
        if (contact_types == ["ohmic", "schottky"] and statistics == "boltzmann"
                and solver["mobility"]["model"] == "constant"
                and solver["recombination"] == ["srh"] and not srh_doping):
            population_strategy = "thermionic silicon diode"
        elif (contact_types == ["ohmic"] * 3 and statistics == "fermi_dirac"
              and solver["mobility"]["model"] == "masetti"
              and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
              and set(solver["recombination"]) == {"srh", "auger"} and srh_doping
              and not solver.get("auger_with_generation")):
            population_strategy = "Fermi silicon bipolar voltage sweep"
    for keyword in ("digits", "rel_err_control", "err_ref_poisson_V", "err_ref_electron_cm3", "err_ref_hole_cm3"):
        if (math_cfg.get(keyword) is not None and not options.pn2d_population
                and not population_strategy and not split_electron_initialization and not igbt_breakdown):
            _decision(decisions, keyword, math_cfg[keyword], None, None,
                      "Recorded without loosening Vela convergence tolerances", "W201")
    for ignored in math_cfg["ignored"]:
        _decision(decisions, ignored["keyword"], ignored["value"], None, None,
                  "Recorded and ignored", ignored["finding_id"])
    bank_rose_requested = any(active_bank_rose_threshold(stage, math_cfg) is not None
                              for stage in ir["stages"])
    if (not split_electron_initialization and not igbt_breakdown and not slot_idvd_population
            and not options.pn2d_population and not bvmethods_strategy
            and not (sidecar or {}).get("bvmethods_operator_profile")):
        for key in ("line_search_damping", "not_damped"):
            if key in math_cfg and not (key == "not_damped" and bank_rose_requested):
                _decision(decisions, key, math_cfg[key], None, None,
                          "Vendor damping is not implemented by the legacy emitter", "W201")
    threads = options.threads if options.threads is not None else math_cfg["number_of_threads"]
    plan = {"schema": SCHEMA_ID, "cmd": {"path": cmd_name, "sha256": sha, "execution_ir": "execution_ir.json"},
            "work_dir": work_dir, "exit_on_failure": options.exit_on_failure or math_cfg["exit_on_failure"],
            "threads": threads, "inputs": {"mesh_json": "mesh.json", "doping_csv": "doping.csv",
                "materials_json": "materials.json", "mesh_qualification": "mesh_qualification.json",
                "sidecar": None if sidecar is None else Path(cmd_name).stem + ".vela.json"},
            "outputs": {"log": ir["files"]["output"]["resolved"],
                "final_vtu": ir["files"]["plot"]["vela"],
                "pvd": str(Path(ir["files"]["plot"]["vela"]).with_suffix(".pvd")),
                "plot_final_only": options.plot_final_only, "vtu_binary": options.vtu_binary,
                "keep_intermediate": options.keep_intermediate},
            "electrodes": electrodes, "stages": []}
    base = {"format_version": 2, "simulation_type": "dc_sweep", "mesh_file": "mesh.json",
            "node_doping_file": "doping.csv", "materials_file": "materials.json", "doping": [],
            "mesh_geometry": {"node_volume_policy": "barycentric", "require_non_obtuse": False},
            "solver": solver, **_charges(ir, mesh)}
    if area_factor != 1.0:
        plan["outputs"]["area_factor"] = area_factor
    if slot_idvd_population or interface_parallel_hfs:
        base["mesh_geometry"].update(cell_box_policy="average_intersection",
                                     poisson_permittivity_policy="cell_material")
        base["discretization"] = {"poisson_charge_volume_policy": "material_local_box"}
    if report.get("physical_constants_profile", "codata2018") != "codata2018":
        base["physical_constants_profile"] = report["physical_constants_profile"]
    if (not slot_context and solver.get("arithmetic_precision") == "extended80"
            and mesh["doping"].get("number_encoding") == "decimal"):
        base["node_doping_decimal_input"] = True
    if slot_context:
        base.pop("format_version")
        for key in ("scaling", "physical_constants_profile", "mesh_geometry", "discretization",
                    "node_doping_decimal_input"):
            if key in reference:
                base[key] = deepcopy(reference[key])
        _decision(decisions, "Enormal(IALMob)", True, "solver.mobility.model", "ialmob",
                  "Use the validated SLOT mesh, doping, material and IALMob bundle")
    voltages = {e["name"]: e["initial_voltage_V"] for e in electrodes}
    wide_stage_controls = solver.get("arithmetic_precision") == "extended80"
    slot_load_line = wide_stage_controls and slot_profile == "slot_population_bvds_v1"
    sources = deepcopy(ir["stages"])
    groups = []
    for source in sources:
        if (source["kind"] == "initial" and groups and groups[-1][-1]["kind"] == "initial"
                and not (split_electron_initialization and source["index"] in (1, 2))):
            groups[-1].append(source)
        else:
            groups.append([source])
    decks, snapshots = [], {}
    current_targets = {}
    statements = ir["solve"]["statements"]
    previous_statement_index = -1
    global_plot = 0
    for group in groups:
        source = group[-1]
        electron_stage = split_electron_initialization and source["index"] == electron_initialization["index"]
        igbt_voltage_stage = ((split_electron_initialization or igbt_breakdown)
                              and not source.get("current_mode_contacts")
                              and (source["kind"] == "initial" or "voltage_V" in source.get("goal", {})))
        bank_rose_threshold = active_bank_rose_threshold(source, math_cfg)
        if any(active_bank_rose_threshold(stage, math_cfg) is not None for stage in group[:-1]):
            raise DeckEmitError("E120", detail="Bank-Rose requires an independently emitted carrier stage")
        kind = source["kind"]
        statement_index = source["statement_index"]
        for statement in statements[previous_statement_index + 1:statement_index]:
            if statement["kind"] == "set" and statement["mode"] == "voltage":
                current_targets.pop(statement["contact"], None)
        previous_statement_index = statement_index
        if kind == "save":
            if not plan["stages"]:
                raise DeckEmitError("E407", detail="Save precedes a solved stage")
            statement = ir["solve"]["statements"][source["statement_index"]]
            prefix = statement["file_prefix"]
            state = _basename(prefix + ("" if "." in prefix else "_des.sav"), "Save")
            state = str(Path(state).with_suffix(".h5"))
            previous = plan["stages"][-1]
            if previous["output_state"] in [v[0] for v in snapshots.values()]:
                raise DeckEmitError("E407", detail="multiple Save aliases of one stage cannot be emitted")
            previous["output_state"] = state
            decks[-1]["sweep"]["write_state_file"] = state
            snapshots[prefix] = (state, deepcopy(saved_voltages.get(state, voltages)),
                                 decks[-1]["sweep"]["contact"], dict(current_targets))
            _decision(decisions, "Save", prefix, "sweep.write_state_file", state, "HDF5 snapshot", "W205")
            continue
        index = len(decks)
        use_sidecar = not slot_context and sidecar is not None and (not sidecar.get("apply_to") or index in sidecar["apply_to"])
        stage_reltol = stage_reltols.get(str(index))
        if stage_reltol is not None and (kind == "load" or not use_sidecar):
            raise DeckEmitError("E409", file="sidecar", detail=f"Stage {index} cannot override Newton tolerance")
        if index in rebases and kind != "load":
            if set(rebases[index]) - set(voltages):
                raise DeckEmitError("E407", detail="rebase contains an unknown electrode")
            voltages.update({k: _finite(v, k) for k, v in rebases[index].items()})
        input_state = plan["stages"][-1]["output_state"] if decks else None
        load_contact = None
        if kind == "load":
            prefix = ir["solve"]["statements"][source["statement_index"]]["file_prefix"]
            if prefix in snapshots:
                input_state, voltages, load_contact, current_targets = deepcopy(snapshots[prefix])
            elif slot_context and prefix in slot_context["load_states"]:
                input_state = slot_context["load_states"][prefix]
            else:
                raise DeckEmitError("E407", detail=f"Load has no earlier Save: {prefix}")
            _decision(decisions, "Load", prefix, "contacts.bias", voltages, "Saved voltages restored", "W208", index)
        start = deepcopy(voltages)
        goal = source.get("goal")
        contact = goal["contact"] if goal else (load_contact if slot_idvd_population and load_contact
                                                else electrodes[0]["name"])
        if contact not in start:
            raise DeckEmitError("E407", detail=f"unknown goal contact {contact}")
        current = bool(goal and "current_A_per_um" in goal)
        current_contacts = source.get("current_mode_contacts", [])
        if current and contact not in current_contacts:
            raise DeckEmitError("E407", detail="Current goal requires Set(mode current)")
        fixed_current = None
        if kind == "sweep":
            held = [name for name in current_contacts if name != contact]
            if contact in current_contacts and not current:
                raise DeckEmitError("E407", detail=f"Voltage goal for {contact} requires Set(mode voltage)")
            if held:
                if current or len(held) != 1 or held[0] not in current_targets or not input_state:
                    raise DeckEmitError("E407", detail="A voltage sweep can hold one previously reached Current goal")
                fixed_current = {"contact": held[0], "value_A_per_um": current_targets[held[0]]}
            if current:
                current_targets[contact] = goal["current_A_per_um"]
        v0 = start[contact]
        v1 = _finite(goal["voltage_V"], "Goal") if goal and not current else v0
        has_voltage_span = _decimal(v0) != _decimal(v1) if wide_stage_controls else v0 != v1
        wide_checkpoints = wide_stage_controls and not current
        voltages[contact] = v1
        entry = {"index": index, "ir_stage_index": group[0]["index"],
            "kind": "load" if kind == "load" else "equilibrium" if kind == "initial" or (goal and not has_voltage_span and not current) else "sweep",
            "deck": f"simulation_stage{index:02d}.json", "csv": f"stage{index:02d}.csv",
            "input_state": input_state, "output_state": f"stage{index:02d}_state.h5",
            "electrode_voltages_start_V": start, "electrode_voltages_goal_V": deepcopy(voltages),
            "current_file": source["outputs"]["current_file"],
            "plt_write": "all_accepted_steps", "vtu_write": {"per_accepted_step": not options.plot_final_only,
                "series": [], "after_stage": []}, "required_t": [], "sidecar_overrides": []}
        times = []
        for member in group:
            for plot in member["outputs"]["plot_files"]:
                if plot["time"] is None:
                    entry["vtu_write"]["after_stage"].append(plot["vela_pattern"])
                else:
                    t = expand_times(plot["time"], wide=wide_checkpoints)
                    entry["vtu_write"]["series"].append({"file_prefix": plot["file_prefix"], "t": t,
                        "global_index_start": global_plot, "pattern": plot["vela_pattern"]})
                    global_plot += len(t)
                    times.extend(t)
        current_times = source["outputs"]["current_plot_times"]
        if current_times is not None:
            entry["plt_write"] = expand_times(current_times, wide=wide_checkpoints)
            times.extend(entry["plt_write"])
        entry["required_t"] = _ordered_times(times, wide_checkpoints)
        deck = deepcopy(base)
        deck["output_csv"] = entry["csv"]
        deck["contacts"] = [dict(c, bias=start[c["name"]]) for c in contacts]
        use_newton = slot_context or slot_idvd_population or any(c["type"] == "schottky" for c in contacts)
        method = "newton" if use_newton else "gummel_newton"
        if kind == "load":
            method = "frozen_state"
        elif source["equations"] == ["Poisson"]:
            method = "poisson_only"
        cmd_iterations = source["iterations"] or math_cfg["iterations"] or 100
        line_damping = source.get("line_search_damping", math_cfg.get("line_search_damping", 1.0))
        not_damped = source.get("not_damped", math_cfg.get("not_damped", 1000))
        deck["solver"].update(method=method, max_iter=cmd_iterations)
        if (slot_idvd_population and kind == "sweep" and method == "newton"
                and solver["impact_ionization"]["model"] == "none"):
            deck["solver"]["linear_refinement_iterations"] = 6
            _decision(decisions, "SLOT IDSAT", "PhuMob without avalanche",
                      "solver.linear_refinement_iterations", 6,
                      "Allow extra corrections with the same factors when the linear accuracy gate requires them",
                      stage=index)
        if (slot_idvd_population and method == "newton" and
                math_cfg.get("not_damped", 0) >= cmd_iterations and math_cfg.get("line_search_damping", 1) == 1):
            deck["solver"]["line_search"] = False
            _decision(decisions, "NotDamped", math_cfg["not_damped"], "solver.line_search", False,
                      "Use full coupled Newton updates for this CMD stage", stage=index)
        if input_state and not slot_context and not slot_idvd_population and method in ("gummel_newton", "newton"):
            # Coupled continuation must preserve the accepted state. A fresh
            # Gummel pass can destroy a good high-injection Newton predictor.
            deck["solver"].update(method="newton", warm_start=True,
                                  quasi_fermi_reference="contact_majority")
            # A small normalized block residual alone cannot qualify leakage
            # currents. Use the existing source-aware row and closure gates.
            deck["solver"].update(
                quasi_fermi_update_limit_V=0.1,
                carrier_row_convergence={"mode": "enforce", "eps_row": 0.001,
                    "scale_floor": 1e-30, "min_source_scale_fraction": 0.0,
                    "min_source_scale": 1e-18, "min_newton_max_iter": deck["solver"]["max_iter"]},
                continuity_row_scaling={"enabled": True, "flux_fraction": 0.0,
                    "scale_floor": 1e-30, "min_source_scale": 1e-18,
                    "min_weight": 1e-12, "max_weight": 1e18},
                global_continuity_closure={"mode": "enforce", "tolerance": 0.01, "source_floor": 1e-14})
            _decision(decisions, "Coupled", source["equations"], "solver.method", "newton",
                      "Continue the accepted state with referenced quasi-Fermi coordinates", stage=index)
        _decision(decisions, "Iterations", source["iterations"] or math_cfg["iterations"],
                  "solver.max_iter", deck["solver"]["max_iter"], "Stage value takes precedence", "W201", index)
        sweep = {"mode": "iv", "contact": contact, "current_contact": contact,
                 "start": v0, "stop": v1, "step": 1.0,
                 "initial_step": 1.0, "min_step": 1.0, "max_step": 1.0,
                 "growth_factor": 2.0, "shrink_factor": 0.5,
                 "write_vtk": True, "vtk_prefix": f"stage{index:02d}",
                 "vtk_format": "vtu", "vtk_fields": fields, "vtk_binary": options.vtu_binary,
                 "csv_all_contacts": True, "write_state_file": entry["output_state"]}
        if entry["kind"] == "sweep":
            extrapolate = source.get("extrapolate", math_cfg["extrapolate"])
            if not slot_load_line:
                predictor = "linear" if extrapolate else "none"
                sweep["continuation"] = {"predictor": {"mode": predictor}}
                _decision(decisions, "Extrapolate", extrapolate,
                          "sweep.continuation.predictor.mode", predictor,
                          "Use the Quasistationary setting when present, otherwise inherit Math", stage=index)
        # The coupled outer DG solver can warm-start from nonlinear classical
        # Poisson. This retains the initialization budget of a preceding
        # Poisson/eQuantumPotential statement in an explicitly configured DG run.
        poisson_equations = [["Poisson"]]
        if use_sidecar and dg_controls and method != "poisson_only":
            poisson_equations.append(["Poisson", "eQuantumPotential"])
        poisson_stages = [s for s in group if s["equations"] in poisson_equations]
        if input_state:
            sweep["initial_state_file"] = input_state
        elif method != "poisson_only" and poisson_stages:
            # Preserve the original nonlinear Poisson budget when coalescing
            # equilibrium statements. A single block update is not a solve.
            poisson_budget = sum(s["iterations"] or math_cfg["iterations"] or 100
                                 for s in poisson_stages)
            sweep["initialization"] = {"mode": "poisson_block",
                                       "poisson_max_iter": poisson_budget}
            if any("eQuantumPotential" in s["equations"] for s in poisson_stages):
                _decision(decisions, "Poisson eQuantumPotential", poisson_budget,
                          "sweep.initialization.poisson_max_iter", poisson_budget,
                          "Classical Poisson warm start followed by self-consistent outer DG", "W207", index)
            # The preceding nonlinear Poisson solve supplies a converged
            # state. Preserve it for Coupled instead of re-running Gummel.
            deck["solver"].update(method="newton", warm_start=True)
        if (slot_profile and wide_stage_controls and (kind == "initial" or fixed_slot_bias) and method == "newton"
                and deck["solver"].get("population_stopping_rule") == "native_approx"):
            if not math_cfg["rel_err_control"]:
                raise DeckEmitError("E407", detail="SLOT extended80 update stopping requires RelErrControl")
            update = deck["solver"].setdefault("population_update_convergence", {})
            update["digits"] = math_cfg["digits"]
            for metric_key, source_key in (("potential_reference_V", "err_ref_poisson_V"),
                                           ("electron_reference_cm3", "err_ref_electron_cm3"),
                                           ("hole_reference_cm3", "err_ref_hole_cm3")):
                if math_cfg.get(source_key) is not None:
                    update[metric_key] = math_cfg[source_key]
            _decision(decisions, "RelErrControl", True, "solver.population_update_convergence",
                      update, "Use the CMD update metric for the bound SLOT stage", stage=index)
        if entry["kind"] in ("equilibrium", "load") or current:
            sweep["bias_points"] = [v0]
        if split_electron_initialization and source["index"] == 0:
            sweep["initialization"] = {"mode": "poisson_block", "poisson_max_iter": cmd_iterations}
            _decision(decisions, "Coupled", source["equations"], "sweep.initialization",
                      sweep["initialization"], "Build the electron stage seed with nonlinear Poisson",
                      stage=index)
        if kind == "sweep":
            control = source["t_control"]
            controls = {key: control[key] if control[key] is not None else SourceNumber(default)
                        for key, default in (("initial_step", ".1"), ("min_step", ".001"),
                                             ("max_step", "1"), ("increment", "2"), ("decrement", "2"))}
            limits = {key: _decimal(value) for key, value in controls.items()} if wide_stage_controls else controls
            if not 0 < limits["min_step"] <= limits["initial_step"] <= limits["max_step"] <= 1 or limits["increment"] < 1 or limits["decrement"] <= 1:
                raise DeckEmitError("E407", detail="invalid Quasistationary step controls")
            if current:
                if index not in current_starts and not options.defer_current_times and any(t != 1 for t in times):
                    raise DeckEmitError("E407", detail="current-goal Time points need the measured initial current (WP5)")
                target = goal["current_A_per_um"]
                direction = -1 if target < 0 else 1
                current_points = [abs(target)]
                if index in current_starts:
                    initial = _finite(current_starts[index], "initial current")
                    if direction * initial > abs(target):
                        raise DeckEmitError("E407", detail="runner current goals must increase in the selected direction")
                    current_points = sorted(set(direction * (initial + t * (target - initial))
                                                for t in set(times) | {1.0}))
                sweep["voltage_to_current"] = {"switch_voltage_V": v0,
                    "current_points_A_per_um": current_points, "current_direction": direction}
                _decision(decisions, "Current", goal["current_A_per_um"], "sweep.voltage_to_current",
                          sweep["voltage_to_current"], "Runner closes the final current goal; subsequent stages must rebase measured voltages", stage=index)
            elif has_voltage_span:
                intervals = (current_times.get("intervals")
                             if current_times and current_times.get("range") == [0, 1] else None)
                step, initial, minimum, maximum, shrink = _voltage_steps(
                    v0, v1, controls, intervals, wide_stage_controls)
                converted = {"contact": contact, "mode": "voltage", "start_V": v0, "stop_V": v1,
                    "step_V": step, "initial_step_V": initial,
                    "min_step_V": minimum, "max_step_V": maximum,
                    "growth_factor": controls["increment"], "shrink_factor": controls["decrement"],
                    "t_to_bias": {"v0": v0, "v1": v1}}
                entry["sweep"] = converted
                sweep.update(step=step, initial_step=converted["initial_step_V"],
                    min_step=converted["min_step_V"], max_step=converted["max_step_V"],
                    growth_factor=converted["growth_factor"], shrink_factor=shrink,
                    vtk_bias_points=[_bias(v0, v1, t, wide=wide_checkpoints) for t in entry["required_t"]])
                _decision(decisions, "Decrement", controls["decrement"], "sweep.shrink_factor",
                          sweep["shrink_factor"], "C4 retains the divisor; runner uses its reciprocal", stage=index)
            else:
                _decision(decisions, "Goal", goal, "sweep.bias_points", [v0],
                          "Zero voltage span becomes a single equilibrium point", "W211", index)
            if any(e.get("series_resistance_ohm_um", 0) and e["name"] != contact for e in electrodes):
                raise DeckEmitError("E407", detail="runner supports series resistance on the swept contact only")
            resistance = next((e.get("series_resistance_ohm_um", 0) for e in electrodes if e["name"] == contact), 0)
            if resistance:
                if current:
                    raise DeckEmitError("E407", detail="current control and series resistance are mutually exclusive")
                if slot_context:
                    circuit = deepcopy(reference["sweep"]["external_circuit"])
                    if circuit["resistance_ohm_um"] != resistance:
                        raise DeckEmitError("E409", file="sidecar", detail="SLOT reference and CMD resistor differ")
                    circuit["resistance_ohm_um"] = resistance
                    circuit["max_iterations"] = cmd_iterations
                    circuit.get("coupled_update_convergence", {}).pop("diagnostic_csv", None)
                    if slot_load_line:
                        _decision(decisions, "Extrapolate", extrapolate,
                                  "sweep.external_circuit.coupled_state_predictor",
                                  circuit.get("coupled_state_predictor"),
                                  "Use the qualified SLOT load-line predictor", stage=index)
                    sweep["external_circuit"] = circuit
                    if "boundary_control" in reference["sweep"]:
                        sweep["boundary_control"] = deepcopy(reference["sweep"]["boundary_control"])
                else:
                    sweep["external_circuit"] = {"mode": "series_resistor", "resistance_ohm_um": resistance}
        if current:
            entry["sweep"] = {"contact": contact, "mode": "current", "start_V": v0, "stop_V": v0,
                "stop_current_A_per_um": goal["current_A_per_um"], "step_V": 1.0,
                "initial_step_V": 1.0, "min_step_V": 1.0, "max_step_V": 1.0,
                "growth_factor": 1.0, "shrink_factor": 1.0}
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
        if not math_cfg["aval_derivatives"] and "impact_ionization" in deck["solver"]:
            deck["solver"]["impact_ionization"]["source_jacobian"] = "frozen"
        if math_cfg.get("aval_postprocessing"):
            deck["solver"]["impact_ionization"]["coupling_mode"] = "postprocess_only"
            _decision(decisions, "AvalPostProcessing", True,
                      "solver.impact_ionization.coupling_mode", "postprocess_only",
                      "Evaluate impact ionization without adding an avalanche source to the continuity equations",
                      stage=index)
        if fixed_current:
            if deck["solver"]["method"] != "newton" or sweep.get("external_circuit") or entry["kind"] != "sweep":
                raise DeckEmitError("E407", detail="Fixed terminal current requires an independent Newton voltage sweep")
            sweep["fixed_contact_current"] = fixed_current
            entry["fixed_contact_current"] = fixed_current
            _decision(decisions, "Set(mode current)", fixed_current, "sweep.fixed_contact_current",
                      fixed_current, "Hold the previously reached current while sweeping another terminal", stage=index)
        deck["sweep"] = sweep
        if split_electron_initialization and kind == "load":
            deck["solver"].update(state_variables="potential_density", primary_variable_coordinates="unit")
        if (population_strategy or igbt_voltage_stage) and method != "poisson_only":
            update = {"digits": math_cfg["digits"]}
            for key, target in (("err_ref_poisson_V", "potential_reference_V"),
                                ("err_ref_electron_cm3", "electron_reference_cm3"),
                                ("err_ref_hole_cm3", "hole_reference_cm3")):
                if math_cfg.get(key) is not None:
                    update[target] = math_cfg[key]
            stage_solver = deck["solver"]
            stage_solver.update(method="newton", warm_start=True, state_variables="potential_density",
                                primary_variable_coordinates="unit", quasi_fermi_reference="none",
                                quasi_fermi_update_limit_V=0.0, line_search=False,
                                population_stopping_rule="native_approx", population_update_convergence=update)
            if igbt_voltage_stage:
                stage_solver["population_linear_defect"] = "eft"
            stage_solver.setdefault("continuity_row_scaling", {})["enabled"] = False
            stage_solver.setdefault("carrier_row_convergence", {})["mode"] = "report"
            stage_solver.setdefault("global_continuity_closure", {}).update(
                mode="report", tolerance=0.01, source_floor=1e-14)
            if population_strategy == "Fermi silicon bipolar voltage sweep":
                stage_solver["auger_excess_product"] = "classical_np"
            _decision(decisions, "Voltage sweep", population_strategy or "classical Si/SiO2 MOS voltage stage",
                      "solver.population_update_convergence", update,
                      "Use the CMD update metric and Unit population coordinates for coupled Newton", stage=index)
        if igbt_voltage_stage:
            if method != "poisson_only" and not_damped < cmd_iterations:
                bank_rose_threshold = not_damped
            if bank_rose_threshold is None:
                line_search = line_damping < 1.0
                deck["solver"]["line_search"] = line_search
                note = ("Use Vela merit backtracking for the requested damping; "
                        "the Sentaurus minimum damping factor is not reproduced"
                        if line_search else "Use full Newton updates for this CMD stage")
                _decision(decisions, "LineSearchDamping/NotDamped", [line_damping, not_damped],
                          "solver.line_search", line_search, note, "W201" if line_search else None, index)
        if igbt_breakdown and "external_circuit" in sweep:
            circuit = sweep["external_circuit"]
            circuit.update(solver="coupled_newton", max_iterations=cmd_iterations,
                           coupled_linear_solver="direct_bordered",
                           coupled_preserve_contact_potential=True,
                           coupled_step_control="quasistationary",
                           coupled_line_search_mode="merit" if deck["solver"]["line_search"] else "full_step",
                           physical_acceptance_mode="report", load_line_convergence_mode="report",
                           coupled_update_convergence=dict(deck["solver"]["population_update_convergence"],
                                                           mode="report"))
            sweep["doping_well_current"] = True
            _decision(decisions, "Resist", circuit["resistance_ohm_um"], "sweep.external_circuit", circuit,
                      "Use coupled collector load-line Newton for the isothermal IGBT breakdown", stage=index)
        if use_sidecar:
            overrides = {key: deepcopy(value) for key, value in sidecar.items()
                         if key not in reserved_sidecar_keys}
            if stage_reltol is not None:
                overrides.setdefault("solver", {})["reltol"] = stage_reltol
            if "sweep" in overrides:
                for key in ("external_circuit", "voltage_to_current"):
                    if key not in sweep:
                        overrides["sweep"].pop(key, None)
            _merge(deck, overrides,
                   "", entry["sidecar_overrides"], decisions, index)
            circuit = sweep.get("external_circuit")
            default_circuit_solver = ("coupled_newton" if sidecar.get("bvmethods_operator_profile")
                                      else "nested_scalar")
            if circuit and circuit.get("solver", default_circuit_solver) == "coupled_newton":
                if "max_iterations" not in circuit:
                    circuit["max_iterations"] = cmd_iterations
                    _decision(decisions, "Iterations", cmd_iterations,
                              "sweep.external_circuit.max_iterations", cmd_iterations,
                              "Use the effective CMD budget for coupled Newton and adaptive stepping",
                              stage=index)
            if gradient := sidecar.get("high_field_gradient_discretization"):
                mobility = deck["solver"]["mobility"]
                if "_field" not in mobility["model"] or mobility.get("high_field_driving_force") != "quasi_fermi_gradient":
                    raise DeckEmitError("E409", file="sidecar", detail="gradient recovery requires active high-field GradQF mobility")
                mobility["high_field_gradient_discretization"] = gradient
                key = "solver.mobility.high_field_gradient_discretization"
                entry["sidecar_overrides"].append(key)
                _decision(decisions, "high_field_gradient_discretization", gradient,
                          key, gradient, "Explicit numerical gradient recovery; mobility law and coefficients unchanged", "W207", index)
            if profile := sidecar.get("avalanche_current_support_profile"):
                avalanche = deck["solver"]["impact_ionization"]
                if avalanche["model"] == "none" or avalanche.get("driving_force") != "quasi_fermi_gradient":
                    raise DeckEmitError("E409", file="sidecar", detail="avalanche profile requires active GradQF avalanche")
                bundle = AVALANCHE_PROFILES[profile]
                for key, value in bundle["mesh_geometry"].items():
                    if key in sidecar.get("mesh_geometry", {}) and sidecar["mesh_geometry"][key] != value:
                        raise DeckEmitError("E409", file="sidecar", detail="partial avalanche profile geometry override")
                _apply_avalanche_profile(deck, profile, math_cfg)
                entry["sidecar_overrides"].append("avalanche_current_support_profile")
                _decision(decisions, "avalanche_current_support_profile", profile,
                          "solver.impact_ionization + mesh_geometry", bundle,
                          "Explicit atomic discretization; coefficients and physical models unchanged", "W207", index)
        explicit_bvmethods = use_sidecar and sidecar.get("bvmethods_operator_profile")
        if explicit_bvmethods or bvmethods_strategy:
            try:
                bundle = apply_bvmethods_profile(deck, ir, entry, sidecar or {}, source_stage=source,
                                                 initial_current=current_starts.get(index))
            except ValueError as error:
                if explicit_bvmethods:
                    raise DeckEmitError("E409", file="sidecar", detail=str(error)) from error
                raise DeckEmitError("E407", detail=str(error)) from error
            if explicit_bvmethods:
                entry["sidecar_overrides"].append("bvmethods_operator_profile")
            _decision(decisions, "bvmethods_operator_profile", explicit_bvmethods or "bvmethods_tri3_qf",
                      "solver.coupled_operator", bundle,
                      "Use the qualified Tri3 population operator for this device and bias control",
                      "W207" if explicit_bvmethods else None, index)
        if options.pn2d_population:
            population_solver = deck["solver"]
            if ({c["name"] for c in contacts} != {"Anode", "Cathode"}
                    or any(c["type"] != "ohmic" for c in contacts)
                    or set(mesh["materials"]) != {"Si"}
                    or population_solver.get("carrier_statistics", {}).get("model", "boltzmann") != "boltzmann"
                    or population_solver.get("coupled_operator", "legacy") != "legacy"
                    or population_solver.get("electron_quantum_potential", {}).get("enabled", False)
                    or kind == "load" or current or "external_circuit" in sweep):
                raise DeckEmitError("E407", detail="PN2D population mode requires a classical two-contact silicon voltage deck")
            population_solver.update(state_variables="potential_density", quasi_fermi_reference="none",
                                     primary_variable_coordinates="unit", quasi_fermi_update_limit_V=0.0,
                                     continuity_row_scaling={"enabled": False})
            if options.compensated_population:
                population_solver["compensated_population_state"] = True
            if method != "poisson_only":
                if not math_cfg["rel_err_control"]:
                    raise DeckEmitError("E407", detail="PN2D population stopping requires RelErrControl")
                update = {"digits": math_cfg["digits"],
                          "potential_reference_V": math_cfg.get("err_ref_poisson_V", 0.0258)}
                for reference, key in (("electron_reference_cm3", "err_ref_electron_cm3"),
                                       ("hole_reference_cm3", "err_ref_hole_cm3")):
                    if math_cfg.get(key) is not None:
                        update[reference] = math_cfg[key]
                population_solver.update(method="newton", warm_start=True,
                                         population_stopping_rule="native_approx",
                                         population_update_convergence=update)
                if line_damping == 1.0 and not_damped >= population_solver["max_iter"]:
                    population_solver["line_search"] = False
                    _decision(decisions, "LineSearchDamping/NotDamped", [line_damping, not_damped],
                              "solver.line_search", False, "Use undamped Newton for this CMD stage", stage=index)
                for gate in ("carrier_row_convergence", "global_continuity_closure"):
                    population_solver.setdefault(gate, {})["mode"] = "report"
                if "block_absolute_convergence" in population_solver:
                    population_solver["block_absolute_convergence"]["mode"] = "report"
                _decision(decisions, "RelErrControl", True, "solver.population_update_convergence", update,
                          "Use the CMD relative update threshold; native RhsMin mapping is unavailable on PN2D",
                          stage=index)
            if entry["kind"] == "sweep" and method == "poisson_only":
                raise DeckEmitError("E407", detail="PN2D population sweep requires coupled continuity equations")
            _decision(decisions, "PN2D population", True, "solver.primary_variable_coordinates", "unit",
                      "Scale the primary potential and concentrations with the existing Unit references", stage=index)
            mobility = population_solver["mobility"]
            avalanche = population_solver["impact_ionization"]
            qualified_recipe = (options.compensated_population
                    and not (use_sidecar and set(sidecar) & {
                        "solver", "mesh_geometry", "avalanche_current_support_profile",
                        "high_field_gradient_discretization"})
                    and population_solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
                    and mobility["model"] == "masetti_field"
                    and mobility.get("high_field_driving_force") == "quasi_fermi_gradient"
                    and avalanche["model"] == "van_overstraeten"
                    and avalanche.get("driving_force") == "quasi_fermi_gradient"
                    and not math_cfg.get("aval_postprocessing")
                    and population_solver.get("arithmetic_precision", "double") == "double")
            if options.compensated_population and avalanche["model"] != "none" and not mesh["qualification"]["non_obtuse"]:
                if not (qualified_recipe and options.pn2d_obtuse_qualification):
                    raise DeckEmitError(
                        "E407", detail="Compensated PN2D avalanche requires a non-obtuse mesh or a qualified obtuse input")
            if qualified_recipe:
                profile = PN2D_OBTUSE_PROFILE if options.pn2d_obtuse_qualification else "element_edge_sg_gss_laux"
                bundle = _apply_avalanche_profile(deck, profile, math_cfg)
                mobility["high_field_gradient_discretization"] = "transport_cell_vector"
                reason = (f"Apply the qualified assembled-edge bundle for {options.pn2d_obtuse_qualification}"
                          if options.pn2d_obtuse_qualification
                          else "Apply the complete qualified bundle on the non-obtuse mesh")
                _decision(decisions, "PN2D GradQF avalanche", profile,
                          "solver.impact_ionization + mesh_geometry", bundle,
                          reason, stage=index)
        solver = deck["solver"]
        if solver.get("state_variables") == "potential_density":
            solver.setdefault("coupled_operator", "legacy")
            solver.setdefault("carrier_statistics", {"model": "boltzmann"})
        circuit = sweep.get("external_circuit")
        if circuit and not slot_context and circuit.get("solver", "nested_scalar") == "nested_scalar":
            sweep.setdefault("boundary_control", {})["adaptive_outer_continuation"] = True
        sentaurus_steps = (options.pn2d_population or population_strategy or igbt_voltage_stage
                           or (use_sidecar and sidecar.get("sentaurus_step_control")))
        if sentaurus_steps and entry.get("sweep", {}).get("mode") == "voltage":
            # Use the CMD Goal and requested output biases as the only
            # landing targets. Do not insert a second MaxStep-based grid.
            sweep.update(step=v1 - v0, step_growth_mode="newton_iterations",
                         stop_below_minimum_step=True, preserve_step_after_output_clip=True)
            _decision(decisions, "Plot", "requested output voltages",
                      "sweep.preserve_step_after_output_clip", True,
                      "Retain the proposed step after a successful first-attempt output landing", stage=index)
            retries = math.ceil((math.log(controls["max_step"]) - math.log(controls["min_step"]))
                                / math.log(controls["decrement"]))
            if retries > 2_147_483_647:
                raise DeckEmitError("E407", detail="Quasistationary controls imply an unrepresentable retry count")
            sweep["max_retries"] = retries
            entry["sweep"]["step_V"] = v1 - v0
        if str(index) in stage_vtk_biases:
            if entry.get("sweep", {}).get("mode") == "current":
                raise DeckEmitError("E409", file="sidecar", detail="stage_vtk_bias_points requires known voltage targets")
            output_targets = sweep.get("vtk_bias_points", [])
            required = sweep.get("required_bias_points", []) + output_targets
            targets = [v0, v1, *required]
            selected = []
            for bias in stage_vtk_biases[str(index)]:
                target = next((v for v in targets if math.isclose(bias, v, rel_tol=0., abs_tol=1e-12)), None)
                if target is None:
                    raise DeckEmitError("E409", file="sidecar", detail=f"Stage {index} has no voltage target {bias:g} V")
                selected.append(target)
            sweep.update(write_vtk=False, vtk_bias_points=selected)
            if required:
                sweep["required_bias_points"] = required
            entry["vtu_write"]["per_accepted_step"] = False
            entry["sidecar_overrides"].append("stage_vtk_bias_points")
        if options.diagnostics and kind != "load":
            for name in dict.fromkeys(options.diagnostics):
                if name == "solver-history":
                    deck["solver"].update(diagnostics=True, diagnostic_history=True)
                    _decision(decisions, "--diagnostic", name, "solver.diagnostic_history", True,
                              "Requested solver history", stage=index)
                    continue
                diagnostics = sweep.setdefault("diagnostics", {})
                key = name.replace("-", "_")
                settings = diagnostics.setdefault(key, {})
                settings["enabled"] = True
                if key in ("terminal_balance", "continuity_balance"):
                    settings.setdefault("contacts", [c["name"] for c in deck["contacts"]])
                _decision(decisions, "--diagnostic", name, f"sweep.diagnostics.{key}",
                          settings, "Requested diagnostic report", stage=index)
        if electron_stage:
            if use_sidecar and set(sidecar) & {"solver", "sweep", "bvmethods_operator_profile"}:
                raise DeckEmitError("E409", file="sidecar", detail="Poisson+Electron initialization "
                                    "requires its emitted solver and fixed-bias sweep settings")
            deck["solver"]["poisson_electron_initialization"] = True
            _decision(decisions, "Coupled", source["equations"], "solver.poisson_electron_initialization",
                      True, "Solve population Newton with the hole quasi-Fermi potential held fixed",
                      stage=index)
        if bank_rose_threshold is not None:
            schottky_bank_rose = (population_strategy == "thermionic silicon diode" and line_damping == 1
                                  and not options.pn2d_population and not (use_sidecar and set(sidecar) & {
                                      "solver", "sweep", "bvmethods_operator_profile"}))
            if not electron_stage and not schottky_bank_rose:
                raise DeckEmitError("E120", detail="Bank-Rose requires the classical fixed-voltage Schottky "
                                    "population solver and LineSearchDamping=1 on the carrier stage")
            bank_rose = {"enabled": True, "not_damped": bank_rose_threshold}
            if electron_stage and line_damping != 1:
                bank_rose["min_damping"] = line_damping
            deck["solver"].update(bank_rose=bank_rose, line_search=False, line_search_mode="merit",
                                  damping_factor=1.0, stable_merit_comparison=False)
            if "solver-history" in options.diagnostics:
                sweep.setdefault("diagnostics", {})["newton_history"] = {"enabled": True}
            _decision(decisions, "NotDamped", bank_rose_threshold, "solver.bank_rose", bank_rose,
                      "Use Vela Algorithm Global after the effective CMD threshold", stage=index)
        if any(c["type"] == "schottky" for c in contacts) and deck["solver"]["method"] not in ("newton", "frozen_state"):
            raise DeckEmitError("E407", detail="thermionic Schottky contacts require the Newton path")
        geometry = deck["mesh_geometry"]
        qualified_obtuse = (options.pn2d_obtuse_qualification
                            and geometry == AVALANCHE_PROFILES[PN2D_OBTUSE_PROFILE]["mesh_geometry"])
        if not slot_context and not qualified_obtuse and geometry.get("node_volume_policy") == "mixed_voronoi":
            if mesh["angles"]["obtuse_element_count"] or not mesh["qualification"]["non_obtuse"]:
                raise DeckEmitError("E408", policy="mixed_voronoi", n=mesh["angles"]["obtuse_element_count"])
            geometry["require_non_obtuse"] = True
        if sidecar and kind == "load" and deck["solver"]["method"] != "frozen_state":
            raise DeckEmitError("E409", file="sidecar", detail="Load must retain frozen_state")
        if wide_stage_controls and not current:
            control_keys = ("start", "stop", "step", "initial_step", "min_step", "max_step",
                            "growth_factor", "shrink_factor")
            decimal_sweep = {key: str(_decimal(sweep[key])) for key in control_keys if key in sweep}
            if "external_circuit" in sweep:
                decimal_sweep["resistance_ohm_um"] = str(_decimal(sweep["external_circuit"]["resistance_ohm_um"]))
            temperature = deck["solver"].get("temperature_K", 300)
            command_temperature = ir["physics"].get("temperature_K")
            if isinstance(command_temperature, SourceNumber) and temperature == command_temperature:
                temperature = command_temperature
            decimal_solver = {"temperature_K": str(_decimal(temperature))}
            if slot_profile and (kind == "initial" or fixed_slot_bias) and method == "newton":
                update = deck["solver"].get("population_update_convergence", {})
                references = {key: str(_decimal(update[key]))
                              for key in ("potential_reference_V", "electron_reference_cm3", "hole_reference_cm3")
                              if key in update}
                if references:
                    decimal_solver["population_update_convergence"] = references
            if slot_context and slot_context.get("source_coefficients"):
                decimal_solver["slot_source_coefficients"] = slot_context["source_coefficients"]
                deck["solver"]["extended80_stage_profile"] = slot_profile
            if slot_idvd_population:
                decimal_solver["slot_source_coefficients"] = _slot_idvd_coefficients(report, temperature)
                deck["solver"]["extended80_stage_profile"] = slot_profile
            deck["decimal_stage_controls"] = {
                "contacts": {item["name"]: str(_decimal(item["bias"])) for item in deck["contacts"]},
                "sweep": decimal_sweep,
                "solver": decimal_solver,
            }
            for key in ("bias_points", "vtk_bias_points"):
                if key in sweep:
                    decimal_sweep[key] = [str(_decimal(value)) for value in sweep[key]]
        plan["stages"].append(entry)
        decks.append(deck)
    if not decks:
        raise DeckEmitError("E407", detail="no executable stages")
    if sidecar and any(i >= len(decks) for i in sidecar.get("apply_to", [])):
        raise DeckEmitError("E409", file="sidecar", detail="apply_to names an absent stage")
    if stage_reltols.keys() - {str(index) for index in range(len(decks))}:
        raise DeckEmitError("E409", file="sidecar", detail="stage_newton_reltol names an absent stage")
    if stage_vtk_biases.keys() - {str(index) for index in range(len(decks))}:
        raise DeckEmitError("E409", file="sidecar", detail="stage_vtk_bias_points names an absent stage")
    result = StagePlanResult(plan, decks, decisions, deepcopy({"ir": ir, "mesh": mesh, "report": report,
        "work_dir": work_dir, "cmd_name": cmd_name, "sha": sha, "options": options,
        "sidecar": sidecar, "rebases": rebases, "current_starts": current_starts,
        "saved_voltages": saved_voltages, "slot_context": slot_context}))
    try:
        _validate_result(result)
    except DeckEmitError as error:
        if sidecar:
            raise DeckEmitError("E409", file="sidecar", detail=error.message) from error
        raise
    return result


def rebase_stage(result: StagePlanResult, stage_index: int, reached_voltages_V: dict,
                 *, update_saved_state: bool = False) -> StagePlanResult:
    """Regenerate this and later stages from measured voltages, preserving snapshots."""
    if not isinstance(stage_index, int) or not 0 <= stage_index < len(result.decks):
        raise DeckEmitError("E407", detail="invalid rebase stage index")
    context = deepcopy(result._context)
    if not context:
        raise DeckEmitError("E407", detail="rebase requires the original emitter result")
    context["rebases"][stage_index] = deepcopy(reached_voltages_V)
    if update_saved_state and stage_index:
        previous = result.stage_plan["stages"][stage_index - 1]
        context["saved_voltages"][previous["output_state"]] = {
            **previous["electrode_voltages_start_V"], **reached_voltages_V}
    return _emit(**context)


def bind_current_start(result: StagePlanResult, stage_index: int,
                       initial_current_A_per_um: float, reached_voltages_V: dict) -> StagePlanResult:
    """Resolve Current-goal Time points from the preceding accepted CSV state."""
    if result.stage_plan["stages"][stage_index].get("sweep", {}).get("mode") != "current":
        raise DeckEmitError("E407", detail="current start binding requires a Current stage")
    context = deepcopy(result._context)
    context["current_starts"][stage_index] = _finite(initial_current_A_per_um, "initial current")
    context["rebases"][stage_index] = deepcopy(reached_voltages_V)
    return _emit(**context)


def write_stage_plan(out_dir: Path, result: StagePlanResult) -> list[Path]:
    """Validate before writing stage_plan, decks and mapping decisions."""
    _validate_result(result)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    documents = {"stage_plan.json": result.stage_plan, "decisions.json": result.decisions}
    documents.update({s["deck"]: d for s, d in zip(result.stage_plan["stages"], result.decks)})
    paths = []
    for name, doc in documents.items():
        path = out_dir / name
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=True, allow_nan=False) + "\n", encoding="utf-8")
        paths.append(path)
    return paths
