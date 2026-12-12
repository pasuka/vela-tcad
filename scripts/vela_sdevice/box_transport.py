"""Resolve the explicit MOS element-box path from the requested equations and contact roles."""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class BoxTransport:
    contacts: tuple[str, ...]
    quantum: bool
    ramps: tuple[str, ...]
    compensated: bool

    @classmethod
    def from_command(cls, ir, *, compensated=False):
        if not ir or not ir["verdict"]["accepted"]:
            raise ValueError("--mos-box-transport requires an accepted CMD")
        electrodes = ir["electrodes"]
        names = tuple(e["name"] for e in electrodes)
        if len(names) != 4 or len(set(names)) != 4 or any(e["attributes"] for e in electrodes):
            raise ValueError("MOS box transport requires four distinct voltage contacts without contact overrides")
        math = ir["math"]
        if (math.get("arithmetic_precision", "double") != "double" or not math["rel_err_control"]
                or math["break_criteria"] or math["compute_ionization_integrals"]):
            raise ValueError("MOS box transport requires double precision and RelErrControl without breakdown controls")
        physics = ir["physics"]
        models = {item["key"] for item in physics["effective"]}
        required = {"Fermi", "EffectiveIntrinsicDensity.OldSlotboom", "Mobility.DopingDependence",
                    "Mobility.Enormal", "Mobility.eHighFieldSaturation", "Mobility.hHighFieldSaturation",
                    "Recombination.SRH"}
        quantum = "eQuantumPotential" in models
        if (models - {"eQuantumPotential"} != required or physics["temperature_K"] != 300
                or physics.get("scoped")):
            raise ValueError("MOS box transport requires uniform 300 K Fermi/OldSlotboom, "
                             "doping-dependent high-field mobility with Enormal, and SRH")
        stages = ir["stages"]
        initial = {"Poisson", "eQuantumPotential"} if quantum else {"Poisson"}
        coupled = initial | {"Electron", "Hole"}
        if (len(stages) not in (3, 4) or [s["kind"] for s in stages[:2]] != ["initial", "initial"]
                or set(stages[0]["equations"]) != initial or set(stages[1]["equations"]) != coupled
                or any(s.get("current_mode_contacts") for s in stages)):
            raise ValueError("MOS box transport requires Poisson and coupled initialization before voltage sweeps")
        ramps = []
        for stage in stages[2:]:
            goal = stage.get("goal") or {}
            if (stage["kind"] != "sweep" or set(stage["equations"]) != coupled or "voltage_V" not in goal
                    or goal.get("contact") not in names or goal["contact"] in ramps):
                raise ValueError("MOS box transport requires distinct coupled voltage goals")
            ramps.append(goal["contact"])
        if compensated and (quantum or len(ramps) != 2):
            raise ValueError("Compensated MOS box transport requires a classical gate sweep")
        return cls(names, quantum, tuple(ramps), compensated)

    def controls(self):
        gate = len(self.ramps) == 2
        data = transport_dg(gate=gate) if self.quantum else transport_dd(gate=gate, deep_off=self.compensated)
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


def transport_dg(*, gate=False, single_device=False, workbench=False):
    solver = {"method": "newton", "warm_start": True, "line_search": True}
    solver.update(state_variables="potential_quasi_fermi",
                  quasi_fermi_reference="contact_basin",
                  quasi_fermi_update_limit_V=0.1 if single_device else 0.025)
    _add_box_transport(solver, quantum=True, prepare=single_device and not workbench, single_device=single_device)
    solver["abstol"] = 1e-12
    _report_closure(solver)
    dg = {"include_insulators": True, "global_discretization": "sentaurus_box",
          "coefficient_mass_ratio": 1.0906506732296395}
    if single_device:
        dg.update(sentaurus_interface_insulator_half_jump_offset=0.0201099255,
                  sentaurus_interface_insulator_at_silicon_reaction_weight=2.596802987,
                  sentaurus_interface_insulator_at_polysilicon_reaction_weight=2.596802987)
    elif gate:
        dg["damping"] = 1.0
    dg.update(outer_absolute_tolerance_V=0.001 if single_device else 0.01,
              outer_max_iterations=80, max_iterations=60)
    solver.update(electron_quantum_potential=dg, max_iter=80, reltol=1e-07)

    return _transport_profile(solver, quantum=True, single_device=single_device)


def _report_closure(solver):
    solver.update(carrier_row_convergence={"mode": "report"}, global_continuity_closure={"mode": "report"})


def _add_box_transport(solver, *, quantum, prepare, single_device=False):
    mobility = {"jacobian_field_derivatives": False, "edge_averaging": "element_box_masetti"}
    if prepare:
        mobility["prepare_box_masetti_lombardi"] = True
    solver.update(
        continuity_row_scaling={"enabled": False},
        srh_density_coupling="quantum_band_edge" if single_device else "sentaurus_default",
        region_resolved_interface_assembly={
            "poisson_charge_node_volume": "signed_transport",
            "transport_edge_geometry": "element_box",
        },
        mobility=mobility,
        carrier_statistics={"sg_formulation": "generalized_einstein" if quantum else "effective_potential"},
    )


def _transport_profile(solver, *, quantum, single_device=False):
    profile = {"schema": "vela.sdevice_sidecar.v1"}
    if single_device:
        profile["apply_to"] = [0, 1, 2, 4, 5]
    profile.update(sentaurus_step_control=True,
                   high_field_gradient_discretization="transport_cell_vector", solver=solver)
    sweep = {} if quantum else {"vtk_fields": ["ElectrostaticPotential"]}
    sweep["diagnostics"] = {"terminal_balance": {
        "enabled": True, "contacts": ["source", "drain", "gate", "substrate"]}}
    profile.update(sweep=sweep, mesh_geometry={
        "node_volume_policy": "barycentric", "require_non_obtuse": False,
        "poisson_permittivity_policy": "cell_material", "cell_box_policy": "delaunay_transfer"})
    return profile
