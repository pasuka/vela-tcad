"""WP4: pure execution-IR to v2 decks and C4 stage plans.

The emitter neither reads command text nor runs a solver. Input paths in the
runner decks are ASCII basenames staged by the WP5 orchestrator.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field
import json
import math
from pathlib import Path
import re

from ..device_policy import sti_population_eligible
from .. import schema_validator as sv
from ..cmd_parser.solve import active_bank_rose_threshold
from ..cmd_parser.syntax import SourceNumber
from ..current_plot import matching_regions, requests as current_plot_requests
from ..physics_selection import bind_physics
from .regional import apply_regional_physics, regional_report, validate_regional_stage
from ..resources import resource_root
from .bvmethods import apply_bvmethods_profile
from .strategies import THERMIONIC, select_voltage_strategies
from .common import DeckEmitError, StageControls, _decimal, _decision, _finite
from .math_resolution import math_resolution
from .physics_resolution import physics_resolution
from .math_controls import (apply_population_linear_defect, apply_precision, apply_stage_math,
                            emit_decimal_controls, apply_population_rhs_controls, mixed_population_policy,
                            record_math_decisions, stage_controls)
from decimal import Decimal, localcontext
from .coefficients import v2_key, _set, slot_idvd_coefficients
from .interfaces import bind_interfaces
from .physics import apply_interface_transport, emit_physics
from .profiles import (AVALANCHE_PROFILES, PN2D_OBTUSE_PROFILE, apply_two_terminal_population,
                       apply_sidecar, apply_voltage_profile)
from .slot import apply_extended_update, apply_idvd_controls, bind_load_line
from .execution import execution_groups, link_population_secants, resolve_dependencies, solve_resolution
from .solve import _bias, _ordered_times, _voltage_steps, expand_times, step_controls, voltage_ramp

REPO = resource_root()
SCHEMA_ID = "vela.stage_plan.v1"
IMPLICIT_FIELDS = ("ElectrostaticPotential", "eDensity", "hDensity", "DopingConcentration")
# src/io/VtuWriter.cpp owns the C++ catalogue (the header declares its API).
TDR_FIELDS = (
    "ElectrostaticPotential", "eQuantumPotential", "eQuasiFermiPotential", "hQuasiFermiPotential",
    "eDensity", "hDensity", "DopingConcentration", "DonorConcentration",
    "AcceptorConcentration", "SpaceCharge", "ElectricField", "eCurrentDensity",
    "hCurrentDensity", "TotalCurrentDensity", "ConductionCurrentDensity",
    "eMobility", "hMobility", "eVelocity", "hVelocity", "eLifetime", "hLifetime", "srhRecombination",
    "AugerRecombination", "Band2BandGeneration", "AvalancheGeneration",
    "TotalRecombination", "eAlphaAvalanche", "hAlphaAvalanche", "eIonIntegral",
    "hIonIntegral", "MeanIonIntegral", "BandGap", "BandgapNarrowing",
    "EffectiveBandGap", "ElectronAffinity", "ConductionBandEnergy", "ValenceBandEnergy",
    "IntrinsicDensity", "LatticeTemperature", "EffectiveIntrinsicDensity",
    "eEffectiveStateDensity", "hEffectiveStateDensity",
    "eEparallel", "hEparallel", "eEnormal", "hEnormal", "eGradQuasiFermi", "hGradQuasiFermi",
)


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
    equilibrium_seed: str | None = None
    population_linear_defect: str | None = None
    two_terminal_population: bool = False
    allow_mixed_extended80: bool = False
    population_rhs_controls: bool = False


@dataclass
class StagePlanResult:
    stage_plan: dict
    decks: list[dict]
    decisions: list[dict]
    # Regeneration preserves save/load snapshots, controls and sidecar decisions
    # when an earlier stage stops before its goal. These are not part of C4.
    _context: dict = field(default_factory=dict, repr=False)
    solve_groups: list = field(default_factory=list, repr=False)
    input_stages: dict = field(default_factory=dict, repr=False)


_SLOT_IDVD_PROFILE = "slot_population_phumob_fixed_bias_v1"
_STI_BV_PROFILE = "sti_population_bv_v1"


def _sti_bv_coefficients(report, temperature):
    result = slot_idvd_coefficients(report, temperature)
    with localcontext() as context:
        context.prec = 50
        factors = {"B": Decimal("0.01"), "C": Decimal("0.01") ** (Decimal(5) / 3),
                   "N0": Decimal("1e6"), "N1": Decimal("1e6"), "N2": Decimal("1e6"),
                   "delta": Decimal("1e-4"), "eta": Decimal("100"), "l_crit": Decimal("0.01")}
        for row in report["solver_parameters"]:
            if row["section"] == "EnormalDependence":
                key = v2_key(row["target"]).removeprefix("solver.")
                result[key] = str(Decimal(row["decimal_par"]) * factors.get(row["parameter"], 1))
    return result


def _basename(value: str, label: str) -> str:
    if not re.fullmatch(r"[A-Za-z0-9._-]+", value) or value in (".", ".."):
        raise DeckEmitError("E407", detail=f"{label} must be an ASCII basename")
    return value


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
                    slot_context: dict | None = None, metal_reduction: dict | None = None) -> StagePlanResult:
    """Generate a deterministic C4 plan and runner decks without mutating inputs."""
    try:
        return _emit(ir, mesh_qualification, materials_report, work_dir, cmd_basename,
                     cmd_sha256, options or EmitOptions(), sidecar, {}, slot_context=slot_context,
                     metal_reduction=metal_reduction)
    except DeckEmitError:
        raise
    except (KeyError, TypeError, IndexError, ValueError, OverflowError) as error:
        raise DeckEmitError("E407", detail=f"malformed emitter input: {error}") from error


def _emit(ir: dict, mesh: dict, report: dict, work_dir: str, cmd_name: str, sha: str,
          options: EmitOptions, sidecar: dict | None, rebases: dict,
          current_starts: dict | None = None, accepted_controls: dict | None = None,
          slot_context: dict | None = None, metal_reduction: dict | None = None) -> StagePlanResult:
    current_starts = current_starts or {}
    accepted_controls = accepted_controls or {}
    slot_idvd_population = report.get("slot_idvd_population_coordinates", False)
    sti_binding = report.get("sti_ialmob")
    slot_profile = (slot_context.get("stage_profile", "slot_population_bvds_v1") if slot_context
                    else _SLOT_IDVD_PROFILE if slot_idvd_population else None)
    fixed_slot_bias = slot_profile in ("slot_population_fixed_bias_v1", _SLOT_IDVD_PROFILE)
    if not ir["verdict"]["accepted"]:
        raise DeckEmitError(ir["verdict"]["fatal_ids"][0], detail="rejected execution IR")
    two_terminal = options.two_terminal_population or options.pn2d_population
    if options.compensated_population and not two_terminal:
        raise DeckEmitError("E407", detail="compensated population requires a two-terminal population strategy")
    if options.two_terminal_population:
        if options.pn2d_population or options.pn2d_obtuse_qualification or slot_profile:
            raise DeckEmitError("E407", detail="--two-terminal-population conflicts with PN2D or SLOT controls")
    mixed_policy = mixed_population_policy(ir["math"], options)
    try:
        sv.validate(sv.load_schema(REPO / "schemas/vela.sentaurus_execution_ir.v2.schema.json"), ir)
        sv.validate(sv.load_schema(REPO / "schemas/vela.mesh_qualification.v1.schema.json"), mesh)
    except (sv.SchemaError, sv.ValidationError) as error:
        raise DeckEmitError("E407", detail=str(error)) from error
    try:
        bindings = bind_physics(ir["physics"], mesh["regions"])
        if bindings and any(m["role"] == "transport_semiconductor" and m["name"] != "Si"
                            for m in report.get("materials", ())):
            raise ValueError("Scoped bulk Physics requires silicon-only transport")
    except ValueError as error:
        raise DeckEmitError("E407", detail=str(error)) from error
    if report.get("effective_models") and report["effective_models"] != ir["physics"]["effective"]:
        raise DeckEmitError("E407", detail="materials report and CMD select different Physics models")
    for entry in report.get("region_parameters", ()):
        regions = sorted(r["name"] for r in mesh["regions"] if r["material"] == entry["material"])
        if not regions or regions != sorted(row["region"] for row in entry["sources"]):
            raise DeckEmitError("E407", detail="regional PAR inputs differ from the mesh")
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
        protected = {"region_physics", "tau_n_s", "tau_p_s", "auger_cn_cm6_per_s", "auger_cp_cm6_per_s",
                     "srh_doping_dependence", "hole_quantum_potential", "arithmetic_precision",
                     "grad_qf_contact_field", "require_end_to_end_precision",
                     "auger_density_dependence"}
        if options.two_terminal_population and set(sidecar) - {"schema", "description", "stage_vtk_bias_points"}:
            raise DeckEmitError("E409", file="sidecar", detail="--two-terminal-population accepts field snapshots only")
        if protected.intersection(sidecar.get("solver", {})):
            raise DeckEmitError("E409", file="sidecar", detail="physical parameters and arithmetic precision belong to the cmd/par")
    decisions = []
    if slot_context:
        reference = slot_context["reference"]
        solver = deepcopy(reference["solver"])
        solver.pop("arithmetic_precision", None)
        solver.pop("require_end_to_end_precision", None)
    else:
        solver = emit_physics(ir, report, decisions)
    if sti_binding:
        if metal_reduction is None or slot_context:
            raise DeckEmitError("E407", detail="STI IALMob requires its own projected metal mesh")
        solver.update(mobility=deepcopy(sti_binding["mobility"]), state_variables="potential_density",
                      primary_variable_coordinates="unit", coupled_operator="legacy",
                      quasi_fermi_reference="none", quasi_fermi_update_limit_V=0.,
                      population_update={"protection": "local_nonpositive"},
                      normalization={"reference_concentration_cm3": "auto"},
                      continuity_row_scaling={"enabled": False}, recombination_materials=["Si"])
        solver["impact_ionization"].update(
            current_approximation="ialmob_element_density_grad_qf",
            quasi_fermi_gradient_discretization="cell_gradient",
            source_mapping_mode="element_vertex_box_measure", source_jacobian="local_ad",
            ialmob_boundary_field_projection=True,
            contact_electric_field_fallback_scope="contact_node_cell",
            contact_electric_field_fallback_mode="cell_gradient_magnitude")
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
        "bvmethods_operator_profile", "sentaurus_step_control", "sti_ialmob",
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
    apply_precision(solver, ir["math"], mixed_population=mixed_policy is not None)
    if options.allow_mixed_extended80:
        _decision(decisions, "--allow-mixed-extended80", True, "solver.require_end_to_end_precision",
                  False, "Explicit mixed linear solver and state path with extended arithmetic")
    interface_parallel_hfs = apply_interface_transport(solver, ir["math"], mesh, decisions)
    charges = bind_interfaces(ir, mesh, solver, decisions, report, special=bool(
        slot_profile or sti_binding or interface_parallel_hfs or sidecar or options.pn2d_population
        or solver.get("arithmetic_precision") == "extended80"))
    contacts, electrodes = _contacts(ir, mesh, report, decisions)
    if metal_reduction is not None:
        owners = set(metal_reduction["terminals"])
        original = {c["name"]: c for c in contacts}
        if any(name not in original or original[name]["type"] != "ohmic" for name in owners):
            raise DeckEmitError("E407", detail="equipotential metal requires explicitly declared Ohmic terminals")
        if any("current_A_per_um" in (s.get("goal") or {}) for s in ir["stages"]):
            raise DeckEmitError("E407", detail="equipotential metal is limited to voltage-driven stages")
        for row in metal_reduction["blocking_contacts"]:
            terminal = row["terminal"]
            contacts.append({"name": row["name"], "type": "metal_gate", "bias_from": terminal,
                             "work_function_eV": row["work_function_eV"] - _reference_phi(report)})
        _decision(decisions, "--ideal-metal", True, "contacts", metal_reduction,
                  "Use Ohmic Si boundaries and work-function-shifted blocking dielectric boundaries")
        solver["contact_boundary_reconstruction"] = "legacy_node_local"
        _decision(decisions, "--ideal-metal", True, "solver.contact_boundary_reconstruction",
                  "legacy_node_local", "Preserve local doping polarity at shorted Ohmic interfaces")
    if mesh["angles"]["obtuse_element_count"]:
        _decision(decisions, "mesh.angles", mesh["angles"], "mesh_geometry.node_volume_policy",
                  "barycentric", "Imported obtuse elements retained with barycentric volumes")
    suffix = {"vector": "/Vector", "element": "/Element", "scalar": ""}
    fields = [f["data_name"] + suffix[f["component"]]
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
        if (mesh.get("dimension") != 2 or math_cfg["break_criteria"]
                or any(stage.get("current_mode_contacts") or "current_A_per_um" in (stage.get("goal") or {})
                       for stage in source_stages)):
            raise DeckEmitError("E407", detail="AreaFactor requires 2-D voltage control without a global current stop")
        _decision(decisions, "AreaFactor", area_factor, "outputs.area_factor", area_factor,
                  "Convert terminal PLT currents from A/um to A using the specified width in micrometers")
    strategies = select_voltage_strategies(
        ir, solver, mesh, contacts, series_contacts, interface_parallel_hfs=interface_parallel_hfs,
        two_terminal=two_terminal, slot_context=slot_context, sidecar=sidecar,
        semiconductor_gates=(metal_reduction or {}).get("semiconductor_gate_contacts", ()))
    electron_initialization = strategies.electron_initialization
    split_electron_initialization = strategies.split_electron
    igbt_breakdown = strategies.igbt_breakdown
    bvmethods_strategy = strategies.bvmethods
    measurements = current_plot_requests(ir)
    if measurements:
        added = []
        restricted = (ir["plot"]["explicit"] or bvmethods_strategy
                      or (sidecar or {}).get("bvmethods_operator_profile")
                      or "vtk_fields" in (sidecar or {}).get("sweep", {}))
        for entry in measurements:
            req = entry["request"]
            if "scope" in req and not matching_regions(mesh["regions"], req):
                raise DeckEmitError("E407", detail=f"CurrentPlot domain not found: {entry['text']}")
            name = req["data_name"]
            if (not restricted and name + "/Vector" not in fields
                    and (req["component"] == "vector" or name not in fields)):
                added.append(name + suffix[req["component"]])
                fields.append(added[-1])
        _decision(decisions, "CurrentPlot", measurements, "current_plot.json", added,
                  "Evaluate spatial requests on selected current rows. Added implicit nodal fields listed here.")
    # Numerical coordinates do not override the named regions from CMD/PAR.
    regional_population = (
        solver_overrides.get("state_variables") == "potential_density"
        and solver_overrides.get("primary_variable_coordinates") == "unit"
        and set(sidecar) <= {"schema", "description", "solver"}
        and set(solver_overrides) <= {
            "state_variables", "primary_variable_coordinates", "quasi_fermi_reference",
            "quasi_fermi_update_limit_V", "compensated_population_state", "continuity_row_scaling",
        })
    regional = apply_regional_physics(
        ir["physics"], mesh, report, solver,
        special_profile=slot_context or slot_idvd_population or bvmethods_strategy or two_terminal
        or igbt_breakdown or electron_initialization or (sidecar and not regional_population))
    if mixed_policy == "regional_qf_mixed":
        if not regional:
            raise DeckEmitError("E407", detail="--allow-mixed-extended80 requires effective regional Physics "
                                "or compensated two-terminal population")
        solver["require_end_to_end_precision"] = False
    population_strategy = None if regional else strategies.population
    if regional:
        if math_cfg.get("break_at_ion_integral") and not math_cfg.get("compute_ionization_integrals"):
            raise DeckEmitError("E407", detail="BreakAtIonIntegral requires ComputeIonizationIntegrals")
        _decision(decisions, "Regional Physics", solver["region_physics"], "solver.region_physics",
                  solver["region_physics"], "Bind local recombination, mobility and avalanche to named silicon cells")
    if (electron_initialization is not None and not split_electron_initialization
            and active_bank_rose_threshold(electron_initialization, math_cfg) is not None):
        raise DeckEmitError("E120", detail="The independent Poisson+Electron initialization requires "
                            "classical Boltzmann Si/SiO2 interface-parallel PhuMob without BTBT and either "
                            "no avalanche or the projected doped-gate SG breakdown profile")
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
    interface_ref = {} if interface_parallel_hfs else math_cfg.get("interface_hfs_ref_density_cm3", {})
    clipped_avalanche = math_cfg.get("element_volume_avalanche", False)
    avalanche = solver["impact_ionization"]
    density_grad_qf = math_cfg.get("avalanche_density_grad_qf")
    ialmob_source = bool((slot_context or sti_binding) and avalanche.get("current_approximation") == "ialmob_element_density_grad_qf")
    if density_grad_qf is not None and avalanche["model"] != "none":
        if density_grad_qf != ialmob_source:
            raise DeckEmitError("E407", detail="AvalDensGradQF requires a bound IALMob density-gradient "
                                "avalanche source; -AvalDensGradQF requires a different source")
        _decision(decisions, "AvalDensGradQF", density_grad_qf,
                  "solver.impact_ionization.current_approximation", avalanche.get("current_approximation"),
                  "Preserve the requested avalanche current construction")
    if ialmob_source:
        clipped_geometry = bool(sti_binding) or slot_context.get("avalanche_volume_policy") == "clipped_element_voronoi"
        requested = math_cfg.get("element_volume_avalanche")
        if requested is not None and requested != clipped_geometry:
            raise DeckEmitError("E407", detail="ElementVolumeAvalanche disagrees with the bound IALMob source geometry")
        if clipped_geometry:
            avalanche["source_volume_policy"] = "clipped_element_voronoi"
            _decision(decisions, "ElementVolumeAvalanche", requested,
                      "solver.impact_ionization.source_volume_policy", avalanche["source_volume_policy"],
                      "Use independently exported clipped IALMob source shares")
    element_transport = any(interface_ref.values()) or (
        clipped_avalanche and avalanche["model"] != "none" and not ialmob_source)
    sti_bv = sti_population_eligible(sti_binding, metal_reduction, solver, clipped_avalanche,
                                     interface_ref, solver_overrides)
    if sti_bv:
        slot_profile = _STI_BV_PROFILE
        fixed_slot_bias = True
        solver.update(population_stopping_rule="native_approx")
    if element_transport:
        mobility = solver["mobility"]
        if (slot_context or slot_idvd_population or options.pn2d_population
                or (sidecar or {}).get("bvmethods_operator_profile")
                or mobility["model"] != "phumob_field_lombardi"
                or mobility["high_field_driving_force"] != "quasi_fermi_gradient"
                or solver["temperature_K"] != 300.0):
            raise DeckEmitError("E407", detail="Element avalanche volume and interface HFS require the "
                                "300 K classical PhuMob/Enormal/GradQF element transport profile")
        mobility.update(edge_averaging="element_box_phumob",
                        high_field_gradient_discretization="element_vertex_partial_layer",
                        jacobian_field_derivatives=True)
        mobility.setdefault("surface", {})["discretization"] = "element_distance_gradient"
        for carrier, density in interface_ref.items():
            target = f"solver.mobility.{carrier}_interface_hfs_ref_density_cm3"
            mobility[f"{carrier}_interface_hfs_ref_density_cm3"] = density
            _decision(decisions, f"RefDens_{carrier[0]}GradQuasiFermi_EparallelToInterface_HFS",
                      density, target, density, "Use the density-weighted vector drive on Si/insulator elements")
        solver.setdefault("region_resolved_interface_assembly", {})["transport_edge_geometry"] = "element_box"
        if avalanche["model"] != "none":
            if avalanche["model"] != "van_overstraeten" or avalanche["driving_force"] != "quasi_fermi_gradient":
                raise DeckEmitError("E407", detail="PhuMob element avalanche requires Van Overstraeten and GradQF")
            avalanche.update(current_approximation="phumob_element_sg_best_vertex",
                             quasi_fermi_gradient_discretization="cell_gradient",
                             source_mapping_mode="element_vertex_box_measure", source_jacobian="local_ad")
            if clipped_avalanche:
                avalanche["source_volume_policy"] = "clipped_element_voronoi"
                _decision(decisions, "ElementVolumeAvalanche", True,
                          "solver.impact_ionization.source_volume_policy", "clipped_element_voronoi",
                          "Integrate the SG element source over triangle-clipped Voronoi vertex volumes")
    record_math_decisions(math_cfg, source_stages, strategies, decisions,
                          two_terminal=two_terminal,
                          slot_idvd_population=slot_idvd_population,
                          bvmethods_profile=(sidecar or {}).get("bvmethods_operator_profile"))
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
            "solver": solver, **charges}
    if area_factor != 1.0:
        plan["outputs"]["area_factor"] = area_factor
    if slot_idvd_population or interface_parallel_hfs:
        base["mesh_geometry"].update(cell_box_policy="average_intersection",
                                     poisson_permittivity_policy="cell_material")
        # Both profiles integrate mobile and dopant charge over only the
        # semiconductor share of each Si/dielectric interface box.
        base["discretization"] = {"poisson_charge_volume_policy": "material_local_box"}
    if element_transport:
        base["mesh_geometry"].update(cell_box_policy="average_intersection",
                                     poisson_permittivity_policy="cell_material",
                                     edge_coupling_policy="assembled_delaunay_fallback")
    if sti_binding:
        base["mesh_geometry"].update(sti_binding["geometry"], cell_box_policy="average_intersection",
                                     poisson_permittivity_policy="cell_material")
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
    groups = execution_groups(source_stages, split_electron_initialization=split_electron_initialization,
                              population_seed=sti_bv and wide_stage_controls,
                              quantum=solver.get("electron_quantum_potential", {}).get("enabled", False))
    if (slot_context or options.pn2d_obtuse_qualification) and options.population_linear_defect is not None:
        raise DeckEmitError("E407", detail="Bound SLOT and qualified obtuse runs cannot override the linear defect")
    defect_applied = False
    rhs_applied = False
    decks, snapshots, solve_groups = [], {}, []
    voltage_plot_indices = {}
    current_targets = {}
    supply = None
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
            if not prefix or prefix in snapshots:
                raise DeckEmitError("E407", detail=f"Save needs a unique nonempty FilePrefix: {prefix!r}")
            state = _basename(prefix + ("" if "." in prefix else "_des.sav"), "Save")
            state = str(Path(state).with_suffix(".h5"))
            if state == options.equilibrium_seed:
                raise DeckEmitError("E407", detail="Save would overwrite the equilibrium seed")
            previous = plan["stages"][-1]
            if previous["output_state"] in [v[0] for v in snapshots.values()]:
                raise DeckEmitError("E407", detail="multiple Save aliases of one stage cannot be emitted")
            previous["output_state"] = state
            decks[-1]["sweep"]["write_state_file"] = state
            snapshots[prefix] = (state, deepcopy(voltages), decks[-1]["sweep"]["contact"],
                                 dict(current_targets), supply)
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
        input_state = plan["stages"][-1]["output_state"] if decks else options.equilibrium_seed
        seeded_equilibrium = not decks and input_state is not None
        if seeded_equilibrium:
            _basename(input_state, "equilibrium seed")
            if kind != "initial" or set(source["equations"]) != {"Poisson", "Electron", "Hole"}:
                raise DeckEmitError("E407", detail="equilibrium seed requires an initial coupled Poisson/Electron/Hole stage")
        load_contact = None
        if kind == "load":
            prefix = ir["solve"]["statements"][source["statement_index"]]["file_prefix"]
            if prefix in snapshots:
                input_state, voltages, load_contact, current_targets, supply = deepcopy(snapshots[prefix])
            elif slot_context and prefix in slot_context["load_states"]:
                input_state = slot_context["load_states"][prefix]
                supply = None
                current_targets.clear()
            else:
                raise DeckEmitError("E407", detail=f"Load has no earlier Save: {prefix}")
            _decision(decisions, "Load", prefix, "contacts.bias", voltages, "Saved voltages restored", "W208", index)
        start = deepcopy(voltages)
        goal, voltage_goals = voltage_ramp(
            source, start, supported=not (wide_stage_controls or series_contacts or slot_context
                                          or slot_idvd_population or metal_reduction or sti_binding))
        contact = goal["contact"] if goal else (load_contact if (slot_idvd_population or supply is not None) and load_contact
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
        # A series circuit steps in supply voltage but restarts the device at its
        # measured terminal voltage. Never feed the latter back as a supply.
        resume_circuit = kind == "sweep" and contact in series_contacts and supply is not None
        v0 = supply if resume_circuit else start[contact]
        v1 = _finite(goal["voltage_V"], "Goal") if goal and not current else v0
        has_voltage_span = _decimal(v0) != _decimal(v1) if wide_stage_controls else v0 != v1
        wide_checkpoints = wide_stage_controls and not current
        voltages[contact] = v1
        voltages.update({g["contact"]: g["stop_V"] for g in voltage_goals})
        entry = {"index": index, "ir_stage_index": group[0]["index"],
            "kind": "load" if kind == "load" else "equilibrium" if kind == "initial" or (goal and not has_voltage_span and not current) else "sweep",
            "deck": f"simulation_stage{index:02d}.json", "csv": f"stage{index:02d}.csv",
            "input_state": input_state, "output_state": f"stage{index:02d}_state.h5",
            "electrode_voltages_start_V": start, "electrode_voltages_goal_V": deepcopy(voltages),
            "current_file": source["outputs"]["current_file"],
            "plt_write": "all_accepted_steps", "vtu_write": {"per_accepted_step": not options.plot_final_only,
                "series": [], "after_stage": []}, "required_t": [], "sidecar_overrides": []}
        if kind == "load" and supply is not None:
            if wide_stage_controls:
                raise DeckEmitError("E407", detail="Load of a series-resistor state requires double precision")
            entry["restored_supply_V"] = supply
        times = []
        for member in group:
            for plot in member["outputs"]["plot_files"]:
                if condition := plot.get("when"):
                    observed = condition["contact"]
                    if (kind != "sweep" or current or not has_voltage_span or observed not in start
                            or (observed != contact and start[observed] == voltages[observed])):
                        raise DeckEmitError("E407", detail="Plot when requires a moving voltage goal")
                    if options.plot_final_only:
                        continue
                    _finite(condition["voltage_V"], "Plot when Voltage")
                    _basename(plot["file_prefix"], "Plot when FilePrefix")
                    name = plot["vela_pattern"]
                    if plot["no_overwrite"]:
                        number = voltage_plot_indices.get(name, 0)
                        voltage_plot_indices[name] = number + 1
                        name = name.replace("NNNN", f"{number:04d}")
                    entry["vtu_write"].setdefault("voltage_events", []).append({
                        **condition, "ascending": (v1 > v0 if observed == contact else
                                                   voltages[observed] > start[observed]), "file": name,
                    })
                elif plot["time"] is None:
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
        deck["contacts"] = [dict(c, bias=start[c.get("bias_from", c["name"])]) for c in contacts]
        use_newton = (regional or slot_context or slot_idvd_population or element_transport or metal_reduction is not None
                      or any(c["type"] == "schottky" for c in contacts))
        method = "newton" if use_newton else "gummel_newton"
        if kind == "load":
            method = "frozen_state"
        elif source["equations"] == ["Poisson"]:
            method = "poisson_only"
        requested = stage_controls(math_cfg, source)
        cmd_iterations = requested["iterations"]
        line_damping = requested["line_search_damping"]
        not_damped = requested["not_damped"]
        deck["solver"].update(method=method, max_iter=cmd_iterations)
        stage = StageControls(deck, entry, decisions, math_cfg, kind, method,
                              cmd_iterations, line_damping, not_damped)
        if slot_idvd_population:
            apply_idvd_controls(stage, solver["impact_ionization"]["model"])
        if input_state and not slot_context and not sti_binding and not slot_idvd_population and method in ("gummel_newton", "newton"):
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
                      ("Continue the accepted state with population coordinates"
                       if use_sidecar and solver_overrides.get("state_variables") == "potential_density"
                       else "Continue the accepted state with referenced quasi-Fermi coordinates"), stage=index)
        if sti_bv:
            deck["solver"]["line_search"] = False
        if sti_bv and (not input_state or sti_binding) and method == "newton":
            deck["solver"].update(
                carrier_row_convergence={"mode": "enforce", "eps_row": 0.001,
                    "scale_floor": 1e-30, "min_source_scale_fraction": 0.0,
                    "min_source_scale": 1e-18, "min_newton_max_iter": deck["solver"]["max_iter"]},
                global_continuity_closure={"mode": "enforce", "tolerance": 0.01, "source_floor": 1e-14})
        _decision(decisions, "Iterations", cmd_iterations,
                  "solver.max_iter", deck["solver"]["max_iter"], "Stage value takes precedence", "W201", index)
        sweep = {"mode": "iv", "contact": contact, "current_contact": contact,
                 "start": v0, "stop": v1, "step": 1.0,
                 "initial_step": 1.0, "min_step": 1.0, "max_step": 1.0,
                 "growth_factor": 2.0, "shrink_factor": 0.5,
                 "write_vtk": True, "vtk_prefix": f"stage{index:02d}",
                 "vtk_format": "vtu", "vtk_fields": fields, "vtk_binary": options.vtu_binary,
                 "csv_all_contacts": True, "write_state_file": entry["output_state"]}
        if "restored_supply_V" in entry:
            sweep.update(frozen_supply_voltage_V=supply, frozen_state_compute_current=True)
        if voltage_goals:
            sweep["voltage_goals"] = voltage_goals
            _decision(decisions, "Goal", source["additional_goals"], "sweep.voltage_goals", voltage_goals,
                      f"Apply simultaneous affine voltage ramps with {contact} as the shared coordinate", stage=index)
        if entry["kind"] == "sweep":
            extrapolate = requested["extrapolate"]
            if not slot_load_line:
                predictor = "linear" if extrapolate else "none"
                sweep["continuation"] = {"predictor": {"mode": predictor}}
                if extrapolate and element_transport:
                    sweep["continuation"]["predictor"]["retry_from_accepted_on_failure"] = True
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
            poisson_budget = sum(stage_controls(math_cfg, s)["iterations"]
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
            apply_extended_update(stage)
        if entry["kind"] in ("equilibrium", "load") or current:
            sweep["bias_points"] = [v0]
        if split_electron_initialization and source["index"] == 0:
            sweep["initialization"] = {"mode": "poisson_block", "poisson_max_iter": cmd_iterations}
            _decision(decisions, "Coupled", source["equations"], "sweep.initialization",
                      sweep["initialization"], "Build the electron stage seed with nonlinear Poisson",
                      stage=index)
        if kind == "sweep":
            controls = step_controls(source["t_control"], wide=wide_stage_controls)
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
                if sti_binding:
                    deck["solver"]["population_derivative_recovery"] = "after_protection"
                    sweep.pop("continuation", None)
                    sweep["external_circuit"] = {
                        "mode": "series_resistor", "resistance_ohm_um": resistance,
                        "solver": "coupled_newton", "coupled_linear_solver": "direct_bordered",
                        "coupled_line_search_mode": "full_step", "coupled_step_control": "quasistationary",
                        "coupled_state_predictor": "linear" if extrapolate else "constant",
                        "physical_acceptance_mode": "report",
                        "load_line_convergence_mode": "enforce", "residual_tolerance_V": 1e-7,
                        "max_iterations": cmd_iterations,
                        "coupled_update_convergence": {
                            **deck["solver"]["population_update_convergence"], "contact_reference_V": 1.0},
                    }
                    metric = sweep["external_circuit"]["coupled_update_convergence"]
                    metric.setdefault("potential_reference_V", 1.)
                    metric.setdefault("electron_reference_cm3", 1e10)
                    metric.setdefault("hole_reference_cm3", 1e10)
                    _decision(decisions, "Extrapolate", extrapolate,
                              "sweep.external_circuit.coupled_state_predictor",
                              sweep["external_circuit"]["coupled_state_predictor"],
                              "Use the bound STI load-line predictor", stage=index)
                elif slot_context:
                    bind_load_line(stage, sweep, reference, resistance,
                                   slot_load_line=slot_load_line, extrapolate=extrapolate if slot_load_line else None)
                else:
                    sweep["external_circuit"] = {"mode": "series_resistor", "resistance_ohm_um": resistance}
        if current:
            entry["sweep"] = {"contact": contact, "mode": "current", "start_V": v0, "stop_V": v0,
                "stop_current_A_per_um": goal["current_A_per_um"], "step_V": 1.0,
                "initial_step_V": 1.0, "min_step_V": 1.0, "max_step_V": 1.0,
                "growth_factor": 1.0, "shrink_factor": 1.0}
        stage_math = math_cfg
        if criteria := source.get("break_criteria"):
            if math_cfg["break_criteria"] or criteria[0]["contact"] not in {e["name"] for e in electrodes}:
                raise DeckEmitError("E407", detail="conflicting or unknown Quasistationary Current criterion")
            if area_factor != 1:
                # Native R is in ohm um, the internal load line uses A/um.
                # A CMD terminal stop applies to the PLT total current in A.
                criteria = [{k: v / area_factor if k.endswith("_A_per_um") and v is not None else v
                             for k, v in rule.items()} for rule in criteria]
                _decision(decisions, "BreakCriteria", source["break_criteria"],
                          "sweep.breakdown", criteria, "Convert total current to A/um once", stage=index)
            stage_math = dict(math_cfg, break_criteria=criteria)
        apply_stage_math(stage_math, deck["solver"], sweep, entry, decisions, index)
        if fixed_current:
            if deck["solver"]["method"] != "newton" or sweep.get("external_circuit") or entry["kind"] != "sweep":
                raise DeckEmitError("E407", detail="Fixed terminal current requires an independent Newton voltage sweep")
            sweep["fixed_contact_current"] = fixed_current
            entry["fixed_contact_current"] = fixed_current
            _decision(decisions, "Set(mode current)", fixed_current, "sweep.fixed_contact_current",
                      fixed_current, "Hold the previously reached current while sweeping another terminal", stage=index)
        deck["sweep"] = sweep
        bank_rose_threshold = apply_voltage_profile(
            stage, split_electron_initialization=split_electron_initialization,
            population_strategy=population_strategy, igbt_voltage_stage=igbt_voltage_stage,
            igbt_breakdown=igbt_breakdown, bank_rose_threshold=bank_rose_threshold)
        if use_sidecar:
            apply_sidecar(stage, sidecar, reserved_sidecar_keys, stage_reltol)
            if entry["kind"] == "equilibrium":
                sweep.pop("continuation", None)
        explicit_bvmethods = use_sidecar and sidecar.get("bvmethods_operator_profile")
        if (use_sidecar and sweep.get("external_circuit", {}).get("bvmethods_density_refinement")
                and not (explicit_bvmethods or bvmethods_strategy)):
            raise DeckEmitError("E409", file="sidecar", detail="bvmethods_density_refinement requires bvmethods_tri3_qf")
        if (use_sidecar and sweep.get("external_circuit", {}).get("coupled_qf_recenter")
                and not (explicit_bvmethods or bvmethods_strategy)):
            raise DeckEmitError("E409", file="sidecar", detail="coupled_qf_recenter requires bvmethods_tri3_qf")
        if explicit_bvmethods or bvmethods_strategy:
            try:
                bundle = apply_bvmethods_profile(deck, ir, entry, sidecar if use_sidecar else {}, source_stage=source,
                                                 initial_current=current_starts.get(index))
            except ValueError as error:
                if explicit_bvmethods:
                    raise DeckEmitError("E409", file="sidecar", detail=str(error)) from error
                raise DeckEmitError("E407", detail=str(error)) from error
            if explicit_bvmethods:
                entry["sidecar_overrides"].append("bvmethods_operator_profile")
            _decision(decisions, "bvmethods_operator_profile", explicit_bvmethods or "bvmethods_tri3_qf",
                      "solver.coupled_operator", bundle,
                      "Use the qualified Tri3 operator for this device and bias control",
                      "W207" if explicit_bvmethods else None, index)
        if two_terminal:
            apply_two_terminal_population(stage, contacts=contacts, mesh=mesh, current=current,
                                          options=options, sidecar=sidecar if use_sidecar else None)
        if apply_population_linear_defect(stage, options.population_linear_defect):
            defect_applied = True
        solver = deck["solver"]
        predictor = sweep.get("continuation", {}).get("predictor", {}).get("mode")
        if predictor == "boltzmann_log_secant" and (
                solver["method"] != "newton" or solver.get("state_variables") == "potential_density"
                or solver.get("carrier_statistics", {}).get("model", "boltzmann") != "boltzmann"
                or solver.get("bandgap_narrowing", {}).get("model", "none") != "none"
                or solver.get("electron_quantum_potential", {}).get("enabled", False)
                or solver.get("split_dd_state") or solver.get("coupled_operator", "legacy") != "legacy"
                or any(key in sweep for key in ("external_circuit", "voltage_to_current", "fixed_contact_current"))
                or wide_stage_controls):
            raise DeckEmitError("E409", file="sidecar",
                                detail="boltzmann_log_secant requires binary64 classical Boltzmann quasi-Fermi "
                                       "Newton with fixed contact voltages and no bandgap narrowing")
        if solver.get("state_variables") == "potential_density":
            solver.setdefault("coupled_operator", "legacy")
            solver.setdefault("carrier_statistics", {"model": "boltzmann"})
        circuit = sweep.get("external_circuit")
        if circuit and not slot_context and circuit.get("solver", "nested_scalar") == "nested_scalar":
            sweep.setdefault("boundary_control", {})["adaptive_outer_continuation"] = True
        sentaurus_steps = (sti_binding or two_terminal or population_strategy or igbt_voltage_stage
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
            if entry["vtu_write"].get("voltage_events"):
                raise DeckEmitError("E409", file="sidecar",
                                    detail="stage_vtk_bias_points cannot be used with Plot when")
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
                if name == "newton-history" and (wide_stage_controls or
                        sweep.get("external_circuit", {}).get("solver") == "coupled_newton"):
                    raise DeckEmitError("E407", detail="Newton attempt CSV requires a double device sweep "
                                        "without coupled load-line Newton")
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
            schottky_bank_rose = (population_strategy == THERMIONIC and line_damping == 1
                                  and not two_terminal and not (use_sidecar and set(sidecar) & {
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
        if regional:
            validate_regional_stage(solver, sweep)
            _decision(decisions, "Effective regional Physics", index, "solver.region_physics",
                      regional_report(ir["physics"], report, solver, bindings),
                      "Resolved solver values in deck units and PAR operands in source units", stage=index)
        geometry = deck["mesh_geometry"]
        qualified_obtuse = (options.pn2d_obtuse_qualification
                            and geometry == AVALANCHE_PROFILES[PN2D_OBTUSE_PROFILE]["mesh_geometry"])
        if not slot_context and not qualified_obtuse and geometry.get("node_volume_policy") == "mixed_voronoi":
            if mesh["angles"]["obtuse_element_count"] or not mesh["qualification"]["non_obtuse"]:
                raise DeckEmitError("E408", policy="mixed_voronoi", n=mesh["angles"]["obtuse_element_count"])
            geometry["require_non_obtuse"] = True
        # An empty field list means "export all" to native runners.
        if ir["plot"]["explicit"] and not deck["sweep"]["vtk_fields"]:
            raise DeckEmitError("E407", detail="PlotExplicit requires at least one recognized Plot field")
        expected_method = "frozen_state" if kind == "load" else None
        if source["equations"] == ["Poisson"]:
            expected_method = "poisson_only"
        actual_method = deck["solver"]["method"]
        if ((expected_method and actual_method != expected_method)
                or (not expected_method and actual_method in ("poisson_only", "frozen_state"))):
            detail = f"Stage {index} must retain {expected_method or 'a carrier solve'}"
            if use_sidecar:
                raise DeckEmitError("E409", file="sidecar", detail=detail)
            raise DeckEmitError("E407", detail=detail)
        if wide_stage_controls and not current:
            emit_decimal_controls(
                stage, ir["physics"].get("temperature_K"), slot_profile=slot_profile,
                fixed_slot_bias=fixed_slot_bias, slot_context=slot_context,
                slot_idvd_population=slot_idvd_population, report=report)
            if sti_bv:
                controls = deck["decimal_stage_controls"]
                coefficients = _sti_bv_coefficients(report, SourceNumber(controls["solver"]["temperature_K"]))
                if not sti_binding:
                    for carrier in ("electron", "hole"):
                        key = f"{carrier}_interface_hfs_ref_density_cm3"
                        coefficients[f"mobility.{key}"] = str(_decimal(interface_ref[carrier]))
                for key, literal in coefficients.items():
                    if not sti_binding or not key.startswith("mobility."):
                        _set(deck, "solver." + key, SourceNumber(literal))
                controls["solver"]["slot_source_coefficients"] = coefficients
                deck["solver"]["extended80_stage_profile"] = slot_profile
                controls["metal_work_functions_eV"] = {
                    row["name"]: row["decimal_work_function_eV"] for row in metal_reduction["blocking_contacts"]}
        if resume_circuit:
            deck["sweep"]["external_circuit"]["initial_inner_voltage_V"] = start[contact]
        accepted = accepted_controls.get(index, {})
        if kind != "load":
            supply = accepted.get("supply_V", v1) if "external_circuit" in deck["sweep"] else None
        if current and "current_A_per_um" in accepted:
            current_targets[contact] = accepted["current_A_per_um"]
        voltages.update(accepted.get("voltages", {}))
        if options.population_rhs_controls and apply_population_rhs_controls(stage, math_cfg):
            rhs_applied = True
        plan["stages"].append(entry)
        decks.append(deck)
        solve_groups.append(group)
    if not decks:
        raise DeckEmitError("E407", detail="no executable stages")
    if options.population_rhs_controls and not rhs_applied:
        raise DeckEmitError("E407", detail="--population-rhs-controls needs a population Newton stage")
    external = [options.equilibrium_seed, *(slot_context or {}).get("load_states", {}).values()]
    input_stages = resolve_dependencies(plan, external)
    if two_terminal and not options.compensated_population:
        link_population_secants(plan["stages"], decks, input_stages, accepted_controls, external)
    if options.population_linear_defect is not None and not defect_applied:
        raise DeckEmitError("E407", detail="--population-linear-defect requires a population Newton stage")
    if sidecar and any(i >= len(decks) for i in sidecar.get("apply_to", [])):
        raise DeckEmitError("E409", file="sidecar", detail="apply_to names an absent stage")
    if (sidecar and sidecar.get("sweep", {}).get("external_circuit", {}).get("bvmethods_density_refinement")
            and not any(deck["sweep"].get("external_circuit", {}).get("bvmethods_density_refinement")
                        for deck in decks)):
        raise DeckEmitError("E409", file="sidecar",
                            detail="bvmethods_density_refinement requires a selected external circuit stage")
    if (sidecar and sidecar.get("sweep", {}).get("external_circuit", {}).get("coupled_qf_recenter")
            and not any(deck["sweep"].get("external_circuit", {}).get("coupled_qf_recenter")
                        for deck in decks)):
        raise DeckEmitError("E409", file="sidecar",
                            detail="coupled_qf_recenter requires a selected external circuit stage")
    if stage_reltols.keys() - {str(index) for index in range(len(decks))}:
        raise DeckEmitError("E409", file="sidecar", detail="stage_newton_reltol names an absent stage")
    if stage_vtk_biases.keys() - {str(index) for index in range(len(decks))}:
        raise DeckEmitError("E409", file="sidecar", detail="stage_vtk_bias_points names an absent stage")
    result = StagePlanResult(plan, decks, decisions, deepcopy({"ir": ir, "mesh": mesh, "report": report,
        "work_dir": work_dir, "cmd_name": cmd_name, "sha": sha, "options": options,
        "sidecar": sidecar, "rebases": rebases, "current_starts": current_starts,
        "accepted_controls": accepted_controls, "slot_context": slot_context, "metal_reduction": metal_reduction}),
        solve_groups=solve_groups, input_stages=input_stages)
    try:
        _validate_result(result)
    except DeckEmitError as error:
        if sidecar:
            raise DeckEmitError("E409", file="sidecar", detail=error.message) from error
        raise
    return result


def rebase_stage(result: StagePlanResult, stage_index: int, reached_voltages_V: dict,
                 *, update_saved_state: bool = False, supply_V=None, current_A_per_um=None) -> StagePlanResult:
    """Regenerate this and later stages from measured voltages, preserving snapshots."""
    if not isinstance(stage_index, int) or not 0 <= stage_index < len(result.decks):
        raise DeckEmitError("E407", detail="invalid rebase stage index")
    context = deepcopy(result._context)
    if not context:
        raise DeckEmitError("E407", detail="rebase requires the original emitter result")
    context["rebases"][stage_index] = deepcopy(reached_voltages_V)
    if update_saved_state and stage_index:
        accepted = {"voltages": {key: _finite(value, key) for key, value in reached_voltages_V.items()}}
        if supply_V is not None:
            accepted["supply_V"] = _finite(supply_V, "accepted supply")
        if current_A_per_um is not None:
            accepted["current_A_per_um"] = _finite(current_A_per_um, "accepted current")
        context["accepted_controls"][stage_index - 1] = accepted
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


def write_stage_plan(out_dir: Path, result: StagePlanResult, *, math_sources=None, physics_defaults=None) -> list[Path]:
    """Validate before writing stage_plan, decks and mapping decisions."""
    _validate_result(result)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    documents = {"stage_plan.json": result.stage_plan, "decisions.json": result.decisions}
    if result.solve_groups:
        documents["physics_resolution.json"] = physics_resolution(result, physics_defaults)
        documents["math_resolution.json"] = math_resolution(result, math_sources)
        documents["solve_resolution.json"] = solve_resolution(result)
    documents.update({s["deck"]: d for s, d in zip(result.stage_plan["stages"], result.decks)})
    paths = []
    for name, doc in documents.items():
        path = out_dir / name
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=True, allow_nan=False) + "\n", encoding="utf-8")
        paths.append(path)
    return paths
