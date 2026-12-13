"""SLOT model and boundary selection from the command, independent of reference file layout."""
from copy import deepcopy
from dataclasses import dataclass


def _require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class SlotTransport:
    narrowing: str
    selection: str
    fixed_bias: bool
    extended: bool
    avalanche_math: tuple[str, ...]

    @property
    def stage_profile(self):
        return "slot_population_fixed_bias_v1" if self.fixed_bias else "slot_population_bvds_v1"

    @classmethod
    def from_command(cls, ir):
        native = {model["key"] for model in ir["physics"]["effective"]}
        common = {"Mobility.Enormal", "Mobility.HighFieldSaturation", "Recombination.SRH", "Recombination.Auger"}
        avalanche_key = "Recombination.Avalanche"
        narrowing_keys = {
            "EffectiveIntrinsicDensity.BennettWilson": "bennett_wilson",
            "EffectiveIntrinsicDensity.NoBandGapNarrowing": "none",
            "EffectiveIntrinsicDensity.OldSlotboom": "old_slotboom",
        }
        selections = native & narrowing_keys.keys()
        _require(len(selections) <= 1, "SLOT requires one bandgap narrowing selection")
        narrowing = narrowing_keys[next(iter(selections))] if selections else "bennett_wilson"
        wide = ir["math"].get("arithmetic_precision") == "extended80"
        fixed_bias = avalanche_key not in native
        _require(native - selections - {"EffectiveIntrinsicDensity.NoFermi", avalanche_key} == common
                 and (wide or (not fixed_bias and narrowing == "old_slotboom")),
                 "SLOT stage binding requires a supported Boltzmann physics and precision profile")
        srh = next(m["parameters"] for m in ir["physics"]["effective"] if m["key"] == "Recombination.SRH")
        avalanche = next((m["parameters"] for m in ir["physics"]["effective"] if m["key"] == "Recombination.Avalanche"), {})
        _require(srh.get("doping_dependence") and (fixed_bias or
                 (avalanche.get("driving_force") == "GradQuasiFermi" and
                  avalanche.get("model", "VanOverstraeten") == "VanOverstraeten")),
                 "SLOT binds SRH(DopingDep) and VanOverstraeten GradQuasiFermi only")
        _require(not fixed_bias or all(not e["attributes"] for e in ir["electrodes"]),
                 "Fixed-bias SLOT requires voltage-driven Ohmic contacts")
        _require(not ir["physics"]["fixed_charges"] and
                 all(not (set(e["attributes"]) - {"resist_ohm_um"}) for e in ir["electrodes"]),
                 "SLOT requires the validated Ohmic contacts and no additional fixed charges")
        avalanche_math = [
            entry for entry in ir["errors"]
            if entry["id"] == "E118" and entry["section"] == "Math"
            and entry["text"].lower() in {"avaldensgradqf", "elementvolumeavalanche"}
        ]
        # This pair selects the prepared SLOT reference discretization only.
        # Other unsupported controls still go through the ordinary SLOT checks.
        bind_avalanche = not fixed_bias and sorted(entry["text"].lower() for entry in avalanche_math) == [
            "avaldensgradqf", "elementvolumeavalanche"
        ]
        return cls(narrowing, next(iter(selections), "Sentaurus default"), fixed_bias, wide,
                   tuple(entry["text"] for entry in avalanche_math) if bind_avalanche else ())

    def for_binding(self, ir):
        """Keep all unrelated diagnostics, including unsupported or incomplete avalanche pairs."""
        qualified = deepcopy(ir)
        if self.avalanche_math:
            qualified["errors"] = [e for e in qualified["errors"] if not (
                e["id"] == "E118" and e["section"] == "Math" and e["text"] in self.avalanche_math)]
        return qualified

    def validate_reference(self, solver):
        _require(solver.get("carrier_statistics", {}).get("model") == "boltzmann" and
                 solver.get("bandgap_narrowing", {}).get("model") == "old_slotboom" and
                 set(solver.get("recombination", [])) == {"srh", "auger"} and
                 solver.get("impact_ionization", {}).get("model") == "van_overstraeten",
                 "SLOT reference physics differs from the validated BVDS configuration")
        if self.avalanche_math:
            impact = solver["impact_ionization"]
            _require(impact.get("driving_force") == "quasi_fermi_gradient" and
                     impact.get("current_approximation") == "ialmob_element_density_grad_qf" and
                     impact.get("source_mapping_mode") == "element_vertex_box_measure",
                     "SLOT avalanche Math controls require the prepared BVDS discretization")


def _is_slot_idvd_profile(ir, mesh):
    keys = {entry["key"] for entry in ir["physics"]["effective"]}
    goals = [stage["goal"] for stage in ir.get("stages", []) if stage.get("goal")]
    idsat = ([goal["contact"] for goal in goals] == ["drain", "gate"]
             and all("voltage_V" in goal for goal in goals))
    return (("Recombination.Avalanche" in keys or idsat)
            and {"Fermi", "Mobility.PhuMob", "Mobility.Enormal", "Mobility.HighFieldSaturation",
                 "Recombination.SRH", "Recombination.Auger"} <= keys
            and {"Si", "PolySilicon"} <= set(mesh["materials"])
            and {e["name"] for e in ir["electrodes"]} == {"source", "drain", "gate", "substrate"})


def _apply_slot_idvd_bgn_default(ir):
    """Resolve the native SLOT IdVd default before PAR projection and deck emission."""
    effective = ir["physics"]["effective"]
    selectors = {entry["key"] for entry in effective
                 if entry["key"].startswith("EffectiveIntrinsicDensity.")}
    if selectors - {"EffectiveIntrinsicDensity.NoFermi"}:
        return False
    effective.append({
        "key": "EffectiveIntrinsicDensity.BennettWilson",
        "parameters": {},
        "status": "supported",
        "vela": "solver.bandgap_narrowing=bennett_wilson",
    })
    effective.sort(key=lambda entry: entry["key"])
    return True
