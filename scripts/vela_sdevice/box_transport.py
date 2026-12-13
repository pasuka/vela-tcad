"""Resolve the explicit MOS element-box path from the requested equations and contact roles."""
from __future__ import annotations

from dataclasses import asdict, dataclass
import math

from .transport_controls import coupled_sweeps, group_stages, transport_contacts


@dataclass(frozen=True)
class DGInterface:
    half_jump: float
    silicon_weight: float
    polysilicon_weight: float

    def __post_init__(self):
        if not math.isfinite(self.half_jump) or abs(self.half_jump) > 1:
            raise ValueError("DG insulator half-jump offset must be in [-1, 1]")
        if not all(math.isfinite(x) and x > 0 for x in (self.silicon_weight, self.polysilicon_weight)):
            raise ValueError("DG interface reaction weights must be finite and positive")


def _dg_branches(ir, names):
    """Each branch sweeps a silicon contact and then the gate from the same initial state."""
    stages = ir["stages"]
    coupled_sweeps([s for s in stages if s["kind"] not in ("save", "load")], quantum=True)
    if [s["kind"] for s in stages[:2]] != ["initial", "initial"]:
        raise ValueError("Expected coupled initialization before the DG branches")
    rest = stages[2:]
    prefix = None
    if rest and rest[0]["kind"] == "save":
        prefix = ir["solve"]["statements"][rest[0]["statement_index"]]["file_prefix"]
        rest = rest[1:]
    branches = [[]]
    for stage in rest:
        if stage.get("current_mode_contacts"):
            raise ValueError("Expected voltage-controlled DG branches")
        if stage["kind"] == "load":
            if not prefix or ir["solve"]["statements"][stage["statement_index"]]["file_prefix"] != prefix:
                raise ValueError("Each DG branch must load the saved equilibrium")
            branches.append([])
            continue
        goal = stage.get("goal") or {}
        if stage["kind"] != "sweep" or "voltage_V" not in goal or goal.get("contact") not in names:
            raise ValueError("Expected a coupled DG voltage sweep")
        branches[-1].append(goal["contact"])
    first = branches[0]
    if len(first) != 2 or first[0] == first[1] or any(branch != first for branch in branches):
        raise ValueError("Each DG branch requires the same two distinct voltage goals")
    # Initialization is grouped. Save reuses its output, Load emits a frozen stage.
    groups = group_stages(stages, split_electron_initialization=False)
    emitted = [group[-1]["kind"] for group in groups if group[-1]["kind"] != "save"]
    active = [i for i, kind in enumerate(emitted) if kind != "load"]
    return tuple(first), tuple(active)


@dataclass(frozen=True)
class BoxTransport:
    contacts: tuple[str, ...]
    quantum: bool
    ramps: tuple[str, ...]
    compensated: bool
    interface: DGInterface | None = None
    active_stages: tuple[int, ...] = ()

    @classmethod
    def from_command(cls, ir, *, compensated=False, interface=None):
        names = transport_contacts(ir, 4)
        physics = ir["physics"]
        models = {item["key"] for item in physics["effective"]}
        required = {"Fermi", "EffectiveIntrinsicDensity.OldSlotboom", "Mobility.DopingDependence",
                    "Mobility.Enormal", "Mobility.eHighFieldSaturation", "Mobility.hHighFieldSaturation",
                    "Recombination.SRH"}
        if interface is not None:
            params = {m["key"]: m["parameters"] for m in physics["effective"]}
            srh = params.get("Recombination.SRH", {})
            if (compensated or models != ((required - {"Fermi"}) | {"eQuantumPotential"})
                    or physics["temperature_K"] != 300 or physics.get("scoped") or physics.get("fixed_charges")
                    or not srh.get("doping_dependence") or not srh.get("temperature_dependence")
                    or any(params[k].get("driving_force") != "GradQuasiFermi"
                           for k in ("Mobility.eHighFieldSaturation", "Mobility.hHighFieldSaturation"))):
                raise ValueError("DG interface calibration requires uniform 300 K Boltzmann box transport "
                                 "with electron quantum potential, GradQF and SRH(DopingDep TempDependence)")
            ramps, active = _dg_branches(ir, names)
            return cls(names, True, ramps, False, interface, active)
        quantum = "eQuantumPotential" in models
        if (models - {"eQuantumPotential"} != required or physics["temperature_K"] != 300
                or physics.get("scoped")):
            raise ValueError("MOS box transport requires uniform 300 K Fermi/OldSlotboom, "
                             "doping-dependent high-field mobility with Enormal, and SRH")
        sweeps = coupled_sweeps(ir["stages"], quantum=quantum)
        if len(sweeps) not in (1, 2) or any(s.get("current_mode_contacts") for s in sweeps):
            raise ValueError("MOS box transport requires one or two voltage sweeps")
        ramps = []
        for stage in sweeps:
            goal = stage.get("goal") or {}
            if ("voltage_V" not in goal
                    or goal.get("contact") not in names or goal["contact"] in ramps):
                raise ValueError("MOS box transport requires distinct coupled voltage goals")
            ramps.append(goal["contact"])
        if compensated and (quantum or len(ramps) != 2):
            raise ValueError("Compensated MOS box transport requires a classical gate sweep")
        return cls(names, quantum, tuple(ramps), compensated)

    def provenance(self):
        source = {"transport_discretization": "element_box", "voltage_goals": list(self.ramps),
                  "quantum": self.quantum, "compensated": self.compensated}
        if self.interface:
            source.update(dg_interface=asdict(self.interface), active_stages=list(self.active_stages))
        return source

    def controls(self):
        gate = len(self.ramps) == 2
        data = (transport_dg(gate=gate, interface=self.interface, active_stages=self.active_stages)
                if self.quantum else transport_dd(gate=gate, deep_off=self.compensated))
        data["sweep"]["diagnostics"]["terminal_balance"]["contacts"] = list(self.contacts)
        return data

    def validate_mesh(self, mesh):
        adjacency = {c["name"]: set(c.get("adjacent_materials", ())) for c in mesh["contacts"]}
        materials = set(mesh["materials"])
        if (set(adjacency) != set(self.contacts) or len(mesh["contacts"]) != 4
                or not {"Si", "SiO2", "PolySilicon"} <= materials <= {"Si", "SiO2", "PolySilicon", "Nitride"}):
            raise ValueError("MOS box transport requires a matching Si/SiO2/polysilicon mesh")
        gates = {name for name, layers in adjacency.items() if layers == {"PolySilicon"}}
        if (len(gates) != 1 or any(adjacency[n] != {"Si"} for n in set(adjacency) - gates)
                or self.ramps[0] in gates or (len(self.ramps) == 2 and self.ramps[1] not in gates)):
            raise ValueError("MOS box transport requires three Si contacts and one polysilicon gate, "
                             "with a Si voltage sweep before any gate sweep")


def transport_dd(*, gate=False, deep_off=False):
    solver = {"method": "newton", "warm_start": True, "line_search": True}
    if deep_off:
        solver["diagnostic_fermi_node_cache"] = True
    solver.update(state_variables="potential_density", primary_variable_coordinates="unit")
    if deep_off:
        solver["compensated_population_state"] = True
    else:
        solver.update(population_stopping_rule="native_approx", population_linear_defect="eft")
        if gate:
            solver.update(reuse_fixed_voltage_bordered_analysis=True, diagnostic_fermi_node_cache=True)
        solver["population_update"] = {"local_retained_fraction": 0.5}
    solver.update(population_predictor_low_density_limit_cm3=1e-50,
                  quasi_fermi_reference="none", quasi_fermi_update_limit_V=0.0)

    _add_box_transport(solver, quantum=False, prepare=gate)
    if deep_off:
        _report_closure(solver)
    return _transport_profile(solver, quantum=False)


def transport_dg(*, gate=False, interface=None, active_stages=(), workbench=False):
    solver = {"method": "newton", "warm_start": True, "line_search": True}
    solver.update(state_variables="potential_quasi_fermi",
                  quasi_fermi_reference="contact_basin",
                  quasi_fermi_update_limit_V=0.1 if interface else 0.025)
    _add_box_transport(solver, quantum=True, prepare=bool(interface) and not workbench, interface=interface)
    solver["abstol"] = 1e-12
    _report_closure(solver)
    dg = {"include_insulators": True, "global_discretization": "sentaurus_box",
          "coefficient_mass_ratio": 1.0906506732296395}
    if interface:
        dg.update(sentaurus_interface_insulator_half_jump_offset=interface.half_jump,
                  sentaurus_interface_insulator_at_silicon_reaction_weight=interface.silicon_weight,
                  sentaurus_interface_insulator_at_polysilicon_reaction_weight=interface.polysilicon_weight)
    elif gate:
        dg["damping"] = 1.0
    dg.update(outer_absolute_tolerance_V=0.001 if interface else 0.01,
              outer_max_iterations=80, max_iterations=60)
    solver.update(electron_quantum_potential=dg, max_iter=80, reltol=1e-07)

    return _transport_profile(solver, quantum=True, active_stages=active_stages)


def _report_closure(solver):
    solver.update(carrier_row_convergence={"mode": "report"}, global_continuity_closure={"mode": "report"})


def _add_box_transport(solver, *, quantum, prepare, interface=None):
    mobility = {"jacobian_field_derivatives": False, "edge_averaging": "element_box_masetti"}
    if prepare:
        mobility["prepare_box_masetti_lombardi"] = True
    solver.update(
        continuity_row_scaling={"enabled": False},
        srh_density_coupling="quantum_band_edge" if interface else "sentaurus_default",
        region_resolved_interface_assembly={
            "poisson_charge_node_volume": "signed_transport",
            "transport_edge_geometry": "element_box",
        },
        mobility=mobility,
        carrier_statistics={"sg_formulation": "generalized_einstein" if quantum else "effective_potential"},
    )


def _transport_profile(solver, *, quantum, active_stages=()):
    profile = {"schema": "vela.sdevice_sidecar.v1"}
    if active_stages:
        profile["apply_to"] = list(active_stages)
    profile.update(sentaurus_step_control=True,
                   high_field_gradient_discretization="transport_cell_vector", solver=solver)
    sweep = {} if quantum else {"vtk_fields": ["ElectrostaticPotential"]}
    sweep["diagnostics"] = {"terminal_balance": {
        "enabled": True, "contacts": ["source", "drain", "gate", "substrate"]}}
    profile.update(sweep=sweep, mesh_geometry={
        "node_volume_policy": "barycentric", "require_non_obtuse": False,
        "poisson_permittivity_policy": "cell_material", "cell_box_policy": "delaunay_transfer"})
    return profile
