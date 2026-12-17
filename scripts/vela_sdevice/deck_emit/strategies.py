"""Pure selection of qualified voltage strategies before per-stage overrides.

Input identity checks (mesh and file digests) belong to the orchestrator.
Keep operator eligibility distinct from explicit profile application and
from the numerical settings written to individual stages.
"""
from __future__ import annotations

from dataclasses import dataclass

from ..cmd_parser.solve import electron_initialization_stage

THERMIONIC = "thermionic silicon diode"
BIPOLAR = "Fermi silicon bipolar voltage sweep"


@dataclass(frozen=True)
class VoltageStrategies:
    bvmethods: bool
    electron_initialization: dict | None
    split_electron: bool
    igbt_breakdown: bool
    population: str | None


def supports_bvmethods_physics(solver, math_cfg, *, poisson_aba=False):
    """Common eligibility for explicit profiles and automatic voltage selection."""
    mobility = solver["mobility"]
    avalanche = solver["impact_ionization"]
    return (math_cfg["aval_derivatives"]
            and solver.get("carrier_statistics", {}).get("model") == "fermi_dirac"
            and avalanche.get("model") == "van_overstraeten"
            and solver.get("band_to_band", {}).get("model", "none") == "none"
            and set(solver.get("recombination", [])) <= {"srh"}
            and solver["temperature_K"] == 300
            and (poisson_aba or (
                mobility["model"] == "masetti_field_lombardi"
                and mobility.get("high_field_driving_force") == "quasi_fermi_gradient"
                and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
                and avalanche.get("driving_force") == "quasi_fermi_gradient")))


def _silicon_population(solver, contacts):
    contact_types = sorted(c["type"] for c in contacts)
    statistics = solver.get("carrier_statistics", {}).get("model", "boltzmann")
    srh_doping = solver.get("srh_doping_dependence", {}).get("enabled", False)
    if (contact_types == ["ohmic", "schottky"] and statistics == "boltzmann"
            and solver["mobility"]["model"] == "constant"
            and solver["recombination"] == ["srh"] and not srh_doping):
        return THERMIONIC
    elif (contact_types == ["ohmic"] * 3 and statistics == "fermi_dirac"
          and solver["mobility"]["model"] == "masetti"
          and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
          and set(solver["recombination"]) == {"srh", "auger"} and srh_doping
          and not solver.get("auger_with_generation")):
        return BIPOLAR
    return None


def select_voltage_strategies(ir, solver, mesh, contacts, series_contacts, *,
                              interface_parallel_hfs, two_terminal, slot_context, sidecar,
                              semiconductor_gates=()):
    source_stages = ir["stages"]
    math_cfg = ir["math"]
    voltage_sweeps = [stage for stage in source_stages if stage["kind"] == "sweep"]
    coupled_dd = {"Poisson", "Electron", "Hole"}
    electron_initialization = electron_initialization_stage(source_stages, ir["electrodes"])

    def classical_stage(stage):
        return (
            not stage.get("current_mode_contacts")
            and ((stage["kind"] == "initial" and set(stage["equations"]) in ({"Poisson"}, coupled_dd))
                 or (stage["kind"] == "sweep" and "voltage_V" in stage.get("goal", {})
                     and set(stage["equations"]) == coupled_dd))
        )

    classical_voltage_stages = bool(voltage_sweeps) and all(classical_stage(s) for s in source_stages)
    # BVMethods and bipolar profiles still require the original stage sequence.
    bvmethods_strategy = (
        not slot_context and sidecar is None
        and classical_voltage_stages
        and not math_cfg.get("aval_postprocessing")
        and solver.get("arithmetic_precision", "double") == "double"
        and supports_bvmethods_physics(solver, math_cfg)
        and solver["recombination"] == ["srh"]
        and "Si" in mesh["materials"] and "SiO2" in mesh["materials"]
        and len(series_contacts) == 1
        and all(stage["goal"]["contact"] in series_contacts for stage in voltage_sweeps)
        and not math_cfg.get("compute_ionization_integrals")
    )
    # Mixed-polarity source backed by a projected conductor and an
    # independent, doped semiconductor gate with its own Ohmic contact.
    projected = [c for c in contacts if "bias_from" in c]
    doped_gate = (len(semiconductor_gates) == 1 and bool(projected)
                  and all(c["type"] == "metal_gate" and c["bias_from"] not in semiconductor_gates
                          for c in projected)
                  and [c["type"] for c in contacts if "bias_from" not in c] == ["ohmic"] * 3
                  and sum(r["material"] == "Si" for r in mesh["regions"]) == 2)
    classical_igbt = (
        not slot_context and not two_terminal
        and interface_parallel_hfs
        and solver.get("band_to_band", {}).get("model", "none") == "none"
        and solver.get("carrier_statistics", {}).get("model", "boltzmann") == "boltzmann"
        and (doped_gate or sorted(c["type"] for c in contacts) == ["metal_gate", "ohmic", "ohmic"])
    )
    split_electron_initialization = (
        classical_igbt and electron_initialization is not None
        and solver["impact_ionization"]["model"] == "none"
    )
    criteria = math_cfg.get("break_criteria", [])
    if not criteria and len(voltage_sweeps) == 1:
        criteria = voltage_sweeps[0].get("break_criteria", [])
    # Only the projected, doped-gate device can keep its independent
    # Poisson+Electron stage with the paired SG avalanche model enabled.
    reduced_bv = (
        doped_gate and electron_initialization is not None
        and not electron_initialization.get("current_mode_contacts")
        and solver["impact_ionization"].get("driving_force") == "quasi_fermi_gradient"
        and bool(voltage_sweeps)
        and all(classical_stage(s) for s in source_stages if s is not electron_initialization)
    )
    igbt_breakdown = (
        classical_igbt and (classical_voltage_stages or reduced_bv) and len(series_contacts) == 1
        and all(stage["goal"]["contact"] in series_contacts for stage in voltage_sweeps)
        and all(contact["type"] == "ohmic" for contact in contacts if contact["name"] in series_contacts)
        and solver["impact_ionization"]["model"] == "van_overstraeten"
        and solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom"
        and math_cfg["aval_derivatives"] and not math_cfg.get("aval_postprocessing")
        and not math_cfg.get("compute_ionization_integrals")
        and len(criteria) == 1
        and criteria[0]["contact"] in series_contacts
        and criteria[0].get("abs_val_A_per_um") is not None
    )
    if igbt_breakdown and reduced_bv:
        split_electron_initialization = True
    population_strategy = None
    if (not slot_context and set(mesh["materials"]) == {"Si"}
            and solver.get("arithmetic_precision", "double") == "double"
            and solver["impact_ionization"]["model"] == "none"
            and not solver.get("electron_quantum_potential", {}).get("enabled", False)
            and math_cfg["rel_err_control"]
            and classical_voltage_stages and not series_contacts):
        population_strategy = _silicon_population(solver, contacts)
    return VoltageStrategies(bvmethods_strategy, electron_initialization,
                             split_electron_initialization, igbt_breakdown, population_strategy)


def supports_two_terminal_population(contacts, mesh, solver, kind, current, sweep, *, pn2d=False):
    """The original PN2D option retains its named contact contract."""
    names = {c["name"] for c in contacts}
    return (len(contacts) == len(names) == 2
            and (not pn2d or names == {"Anode", "Cathode"})
            and all(c["type"] == "ohmic" for c in contacts)
            and "Si" in mesh["materials"] and set(mesh["materials"]) <= {"Si", "Gas"}
            and solver.get("carrier_statistics", {}).get("model", "boltzmann") == "boltzmann"
            and solver.get("coupled_operator", "legacy") == "legacy"
            and not solver.get("electron_quantum_potential", {}).get("enabled", False)
            and (kind != "load" or (not pn2d and solver.get("arithmetic_precision", "double") == "double"))
            and not current and "external_circuit" not in sweep)
