"""Boltzmann bipolar controls for voltage sweeps and a held current terminal."""
from __future__ import annotations

from dataclasses import dataclass

from .physics_selection import model_parameters
from .transport_controls import coupled_sweeps, population_metric, transport_contacts


def _update_metric(math):
    # The held-current reference omits ErrRef. Keep its historical density scales.
    metric = population_metric(math)
    for key in ("electron_reference_cm3", "hole_reference_cm3"):
        metric[key] = float(metric.get(key, 1e7))
    return metric


def bipolar_controls(*, current, contacts, math, defect):
    """Keep emission order and the original floating point tokens of archived decks."""
    solver = {"method": "newton"}
    controls = {"schema": "vela.sdevice_sidecar.v1", "sentaurus_step_control": True}
    if current:
        controls.update(high_field_gradient_discretization="element_box_vertex", mesh_geometry={
            "cell_box_policy": "delaunay_transfer", "poisson_permittivity_policy": "cell_material"})
        solver.update(mobility={"edge_averaging": "element_box", "contact_electric_field_fallback": True},
                      region_resolved_interface_assembly={
                          "transport_edge_geometry": "element_box", "poisson_charge_node_volume": "signed_transport"})
    else:
        solver.update(reltol=1e-8, line_search=False, warm_start=True)
    solver.update(state_variables="potential_density", primary_variable_coordinates="unit")
    update = _update_metric(math)
    if current:
        solver.update(reltol=1e-9, abstol=1e-10, auger_with_generation=False,
                      auger_excess_product="classical_np", population_linear_defect=defect,
                      quasi_fermi_reference="none", quasi_fermi_update_limit_V=0.0,
                      continuity_row_scaling={"enabled": False}, population_update_convergence=update,
                      population_stopping_rule="native_approx")
        sweep = {"voltage_to_current": {"max_inner_voltage_step_V": 0.01}}
    else:
        solver.update(population_stopping_rule="native_approx", population_update_convergence=update,
                      global_continuity_closure={"mode": "report", "tolerance": 0.01, "source_floor": 1e-14},
                      quasi_fermi_reference="none", continuity_row_scaling={"enabled": False},
                      quasi_fermi_update_limit_V=0.0, abstol=1e-9, population_linear_defect=defect,
                      carrier_row_convergence={
                          "mode": "report", "eps_row": 0.001, "scale_floor": 1e-30,
                          "min_source_scale": 1e-18, "min_source_scale_fraction": 0.001,
                          "min_source_global_fraction": 1e-6, "min_flux_scale_fraction": 1e-6,
                          "min_flux_scale": 0.0, "min_newton_max_iter": 200, "min_carrier_density_cm3": 1e16})
        sweep = {"vtk_fields": ["ElectrostaticPotential"], "diagnostics": {
            "terminal_balance": {"enabled": True, "contacts": list(contacts)}}}
    controls.update(solver=solver, sweep=sweep)
    return controls


@dataclass(frozen=True)
class BipolarTransport:
    contacts: tuple[str, ...]
    current: bool
    math: dict
    defect: str

    @classmethod
    def from_command(cls, ir, *, defect=None):
        names = transport_contacts(ir, 3)
        sweeps = coupled_sweeps(ir["stages"])
        if len(sweeps) not in (2, 3):
            raise ValueError("Expected two voltage sweeps with an optional current transition")
        first, last = sweeps[0]["goal"], sweeps[-1]["goal"]
        held = first["contact"]
        current = len(sweeps) == 3
        if (held not in names or last["contact"] not in names or held == last["contact"]
                or "voltage_V" not in first or "voltage_V" not in last or sweeps[0].get("current_mode_contacts")
                or (not current and sweeps[-1].get("current_mode_contacts"))):
            raise ValueError("Expected distinct voltage goals")
        if current:
            switch = sweeps[1]["goal"]
            if (switch["contact"] != held or "current_A_per_um" not in switch
                    or any(s.get("current_mode_contacts") != [held] for s in sweeps[1:])):
                raise ValueError("The current transition must hold the first swept contact")
        physics = ir["physics"]
        models = model_parameters(physics)
        required = ({"EffectiveIntrinsicDensity.OldSlotboom", "Mobility.DopingDependence",
                     "Mobility.HighFieldSaturation", "Recombination.SRH", "Recombination.Auger"} if current
                    else {"EffectiveIntrinsicDensity.BennettWilson", "Recombination.SRH"})
        if (physics["temperature_K"] != 300 or physics.get("fixed_charges") or set(models) != required
                or bool(models["Recombination.SRH"].get("doping_dependence")) != current
                or models.get("Recombination.Auger", {}).get("with_generation")):
            raise ValueError("The Boltzmann bipolar model combination does not match the requested boundary control")
        return cls(names, current, ir["math"], defect or "mp100")

    def controls(self):
        return bipolar_controls(current=self.current, contacts=self.contacts, math=self.math, defect=self.defect)

    def validate_mesh(self, mesh):
        if (set(mesh["materials"]) != {"Si"} or len(mesh["contacts"]) != 3
                or {c["name"] for c in mesh["contacts"]} != set(self.contacts)):
            raise ValueError("Bipolar population control requires three matching contacts in silicon")

    def provenance(self):
        return {"bipolar_population": True, "held_current": self.current, "population_linear_defect": self.defect}
