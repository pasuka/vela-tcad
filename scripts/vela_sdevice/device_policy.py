"""Pure device eligibility rules. No file access, deck mutation or solver execution."""


def terminal_names(ir, count):
    """Preserve declaration order, rejecting missing or ambiguous terminal bindings."""
    names = tuple(e["name"] for e in ir["electrodes"])
    if len(names) != count or len(set(names)) != count or not all(names):
        raise ValueError(f"Expected {count} distinct electrodes")
    return names


def bind_terminal_roles(ir, roles, mapping):
    """Bind an audited role set explicitly. Never guess among equivalent Si ports."""
    names = terminal_names(ir, len(roles))
    if (not isinstance(mapping, dict) or set(mapping) != set(roles)
            or not all(isinstance(name, str) for name in mapping.values())
            or set(mapping.values()) != set(names)):
        raise ValueError("Terminal roles must map one-to-one onto the declared electrodes")
    return {role: mapping[role] for role in roles}


def contact_adjacency(mesh):
    """Index projected material boundaries without silently merging contacts."""
    result = {}
    for contact in mesh.get("contacts", ()):
        name = contact["name"]
        if not name or name in result:
            raise ValueError(f"Missing or duplicate projected terminal {name!r}")
        result[name] = frozenset(contact.get("adjacent_materials", ()))
    return result


def polysilicon_gate(mesh, electrodes):
    """Resolve one poly gate and three Si terminals, ignoring passive dielectric boundaries."""
    names = set(electrodes)
    if len(electrodes) != 4 or len(names) != 4 or not {"Si", "PolySilicon"} <= set(mesh["materials"]):
        return None
    gate = None
    try:
        adjacency = contact_adjacency(mesh)
    except ValueError:
        return None
    for name, layers in adjacency.items():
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


def voltage_goals(stages):
    """Return ordered single-terminal voltage goals, or None for a different sweep family."""
    goals = []
    for stage in stages:
        if stage.get("kind") != "sweep" and not stage.get("goal"):
            continue
        goal = stage.get("goal") or {}
        if (stage.get("additional_goals") or stage.get("current_mode_contacts")
                or not goal.get("contact") or "voltage_V" not in goal):
            return None
        goals.append(goal)
    return goals


def slot_phumob_eligible(ir, mesh):
    keys = {entry["key"] for entry in ir["physics"]["effective"]}
    if not {"Fermi", "Mobility.PhuMob", "Mobility.Enormal", "Mobility.HighFieldSaturation",
            "Recombination.SRH", "Recombination.Auger"} <= keys:
        return False
    names = [e["name"] for e in ir["electrodes"]]
    gate = polysilicon_gate(mesh, names)
    if gate is None:
        return False
    goals = voltage_goals(ir.get("stages", ()))
    if goals is None or any(g["contact"] not in names for g in goals):
        return False
    idsat = len(goals) == 2 and goals[0]["contact"] != gate and goals[1]["contact"] == gate
    return "Recombination.Avalanche" in keys or idsat


def sti_breakdown_roles(ir, profile):
    required = ("drain", "source", "gate", "substrate", "Psub")
    mapping = profile.get("terminal_roles", {key: key for key in required})
    roles = bind_terminal_roles(ir, required, mapping)
    drain = roles["drain"]
    contacts = {e["name"]: e for e in ir["electrodes"]}
    if not (all(e["voltage_V"] == 0 for e in contacts.values()) and
             contacts[drain]["attributes"] == {"resist_ohm_um": 1e12} and
             all(not e["attributes"] for name, e in contacts.items() if name != drain)):
        raise ValueError("STI BV requires the audited electrodes and drain series resistance")
    goals = voltage_goals(ir["stages"])
    if not goals or len(goals) != 1 or goals[0]["contact"] != drain or goals[0]["voltage_V"] <= 0:
        raise ValueError("STI BV requires one positive drain voltage sweep")
    return roles


def sti_population_eligible(sti_binding, metal_reduction, solver, clipped_avalanche,
                            interface_ref, solver_overrides):
    """Select a verified binding or the complete finite-metal population profile."""
    return (bool(sti_binding) or (
        metal_reduction is not None and solver.get("arithmetic_precision") == "extended80"
        and clipped_avalanche and all(interface_ref.get(c, 0) > 0 for c in ("electron", "hole"))
        and solver_overrides.get("state_variables") == "potential_density"
        and solver_overrides.get("primary_variable_coordinates") == "unit"))


def gate_topology(contacts, mesh, semiconductor_gates):
    """Distinguish an independent metal gate from a doped gate with projected conductors."""
    names = {c["name"] for c in contacts}
    if len(names) != len(contacts) or not all(names):
        return None
    projected = [c for c in contacts if "bias_from" in c]
    if not projected:
        if sorted(c["type"] for c in contacts) == ["metal_gate", "ohmic", "ohmic"]:
            return "metal"
        return None
    ohmic = {c["name"] for c in contacts if c["type"] == "ohmic" and "bias_from" not in c}
    gates = set(semiconductor_gates)
    if (len(semiconductor_gates) == 1 and gates <= ohmic and len(ohmic) == len(contacts) - len(projected) == 3
            and all(c["type"] == "metal_gate" and c["bias_from"] in ohmic - gates for c in projected)
            and sum(r["material"] == "Si" for r in mesh["regions"]) == 2):
        return "projected"
    return None


def trenchgate_dc_policy(decks):
    """Validate the entire explicit DC profile before mutating any stage."""
    if len(decks) not in (3, 5) or decks[-1]["sweep"].get("mode") != "iv":
        raise ValueError("Expected the TrenchGate diode or MOS DC stage sequence")
    if len(decks) == 3:
        return "diode"
    if any(d["discretization"].get("poisson_charge_volume_policy") != "material_local_box"
           for d in decks):
        raise ValueError("Expected material-local Poisson charge")
    return "mos"
