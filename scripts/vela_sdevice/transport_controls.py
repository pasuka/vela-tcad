"""Shared CMD checks for the explicit silicon population and box transport choices."""
from copy import deepcopy


def group_stages(stages, *, split_electron_initialization):
    """Group consecutive initialization solves without changing the input IR."""
    sources = deepcopy(stages)
    groups = []
    for source in sources:
        if (source["kind"] == "initial" and groups and groups[-1][-1]["kind"] == "initial"
                and not (split_electron_initialization and source["index"] in (1, 2))):
            groups[-1].append(source)
        else:
            groups.append([source])
    return groups


def transport_contacts(ir, count):
    if not ir or not ir["verdict"]["accepted"]:
        raise ValueError("Transport selection requires an accepted CMD")
    electrodes = ir["electrodes"]
    names = tuple(e["name"] for e in electrodes)
    if len(names) != count or len(set(names)) != count or any(e["attributes"] for e in electrodes):
        raise ValueError(f"Expected {count} distinct ideal contacts without contact overrides")
    math = ir["math"]
    if (math.get("arithmetic_precision", "double") != "double" or not math["rel_err_control"]
            or math["break_criteria"] or math["compute_ionization_integrals"]):
        raise ValueError("Transport selection requires double precision and RelErrControl without breakdown controls")
    return names


def coupled_sweeps(stages, *, quantum=False):
    initial = {"Poisson", "eQuantumPotential"} if quantum else {"Poisson"}
    coupled = initial | {"Electron", "Hole"}
    if (len(stages) < 3 or [s["kind"] for s in stages[:2]] != ["initial", "initial"]
            or set(stages[0]["equations"]) != initial or set(stages[1]["equations"]) != coupled
            or any(s.get("current_mode_contacts") for s in stages[:2])):
        raise ValueError("Expected Poisson and coupled initialization before transport sweeps")
    if any(s["kind"] != "sweep" or set(s["equations"]) != coupled for s in stages[2:]):
        raise ValueError("Expected coupled sweeps with consistent equation sets")
    return stages[2:]


def population_metric(math_cfg, *, pn2d=False):
    """Map Digits and explicit ErrRef values, preserving the PN2D voltage default."""
    # Direct profile callers may supply a partial Math block. Match the CMD
    # default while retaining an explicit Digits=0.
    update = {"digits": math_cfg.get("digits", 5)}
    if pn2d:
        update["potential_reference_V"] = math_cfg.get("err_ref_poisson_V", 0.0258)
    for source, key in (("err_ref_poisson_V", "potential_reference_V"),
                        ("err_ref_electron_cm3", "electron_reference_cm3"),
                        ("err_ref_hole_cm3", "hole_reference_cm3")):
        if math_cfg.get(source) is not None:
            update[key] = math_cfg[source]
    return update
