"""Shared CMD checks for the explicit silicon population and box transport choices."""
from copy import deepcopy


def terminal_names(ir, count):
    """Preserve declaration order, rejecting missing or ambiguous terminal bindings."""
    names = tuple(e["name"] for e in ir["electrodes"])
    if len(names) != count or len(set(names)) != count or not all(names):
        raise ValueError(f"Expected {count} distinct electrodes")
    return names


def bind_terminal_roles(ir, roles, mapping):
    """Bind an audited role set explicitly. Never guess among equivalent Si ports."""
    names = terminal_names(ir, len(roles))
    if set(mapping) != set(roles) or set(mapping.values()) != set(names):
        raise ValueError("Terminal roles must map one-to-one onto the declared electrodes")
    return {role: mapping[role] for role in roles}


def polysilicon_gate(mesh, electrodes):
    """Resolve one poly gate and three Si terminals, ignoring passive dielectric boundaries."""
    names = set(electrodes)
    if len(electrodes) != 4 or len(names) != 4 or not {"Si", "PolySilicon"} <= set(mesh["materials"]):
        return None
    gate = None
    seen = set()
    for contact in mesh.get("contacts", ()):
        name = contact["name"]
        if name in seen:
            return None
        seen.add(name)
        layers = set(contact.get("adjacent_materials", ()))
        if name not in names:
            if not layers or not layers <= {"SiO2", "Nitride"}:
                return None
            continue
        names.remove(name)
        if layers == {"PolySilicon"} and gate is None:
            gate = name
        elif layers != {"Si"}:
            return None
    return gate if not names else None


def group_stages(stages, *, split_electron_initialization):
    """Fuse a leading Poisson warm start only if no boundary is observable.

    Later Poisson statements have an input checkpoint. Grouping them would
    skip that solve because the runner prefers the initial state to a seed.
    """
    sources = deepcopy(stages)
    groups = []
    for source in sources:
        if len(groups) == 1 and len(groups[0]) == 1 and not split_electron_initialization:
            seed = groups[0][0]
            if (seed["kind"] == source["kind"] == "initial"
                    and seed["statement_index"] + 1 == source["statement_index"]
                    and not seed["outputs"]["plot_files"]
                    and set(seed["equations"]) in ({"Poisson"}, {"Poisson", "eQuantumPotential"})
                    and {"Poisson", "Electron", "Hole"} <= set(source["equations"])):
                groups[0].append(source)
                continue
        groups.append([source])
    return groups


def transport_contacts(ir, count):
    if not ir or not ir["verdict"]["accepted"]:
        raise ValueError("Transport selection requires an accepted CMD")
    electrodes = ir["electrodes"]
    names = terminal_names(ir, count)
    if any(e["attributes"] for e in electrodes):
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
