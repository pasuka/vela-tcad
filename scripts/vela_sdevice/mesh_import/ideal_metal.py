"""Project explicitly configured equipotential conductors onto active boundaries."""

from collections import defaultdict
from decimal import Decimal
import math


def project(model, specification, semiconductors):
    raw_functions = specification["work_functions_eV"]
    priority = specification.get("corner_priority", [])
    if (not raw_functions or any(isinstance(value, bool) or not isinstance(value, (int, float))
                                 or not math.isfinite(value) or value <= 0 for value in raw_functions.values())
            or len(set(priority)) != len(priority)):
        raise ValueError("invalid metal work functions or corner priority")
    work_functions = {name: Decimal(getattr(value, "literal", str(value))) for name, value in raw_functions.items()}
    rank = {name: i for i, name in enumerate(priority)}
    regions = model["regions"]
    metals = {r["id"] for r in regions if r["material"] in work_functions}
    if not metals or any(regions[i]["material"] in semiconductors for i in metals):
        raise ValueError("expected conductor regions distinct from the semiconductor")
    owners = defaultdict(list)
    metal_cells = {}
    for cell in model["triangles"]:
        a, b, c = cell["node_ids"]
        if cell["region_id"] in metals:
            metal_cells[cell["id"]] = cell["region_id"]
        for n0, n1 in ((a, b), (b, c), (c, a)):
            owners[tuple(sorted((n0, n1)))].append((cell["id"], cell["region_id"]))

    neighbors = defaultdict(set)
    for edge_owners in owners.values():
        if len(edge_owners) > 2:
            raise ValueError("non-manifold mesh edge")
        members = [cell for cell, region in edge_owners if region in metals]
        for cell in members:
            neighbors[cell].update(members)
    component = {}
    for first in metal_cells:
        if first in component:
            continue
        component[first] = first
        pending = [first]
        while pending:
            for cell in neighbors[pending.pop()]:
                if cell not in component:
                    component[cell] = first
                    pending.append(cell)

    contacts = {}
    terminals = {}
    internal_gates = set()
    for contact in model["contacts"]:
        name = contact["name"]
        if name in contacts or not contact["edge_node_ids"]:
            raise ValueError(f"expected one edge-defined contact named {name}")
        contacts[name] = {"edges": set(), "regions": set()}
        for pair in contact["edge_node_ids"]:
            edge = tuple(sorted(pair))
            edge_owners = owners[edge]
            if len(edge_owners) == 2:
                # An internal Ohmic boundary has one semiconductor side.
                # Si/metal also anchors that conductor to the same terminal.
                silicon = [(c, r) for c, r in edge_owners if regions[r]["material"] in semiconductors]
                if len(silicon) != 1:
                    raise ValueError(f"contact {name} requires one semiconductor side")
                _, active = silicon[0]
                contacts[name]["edges"].add(edge)
                contacts[name]["regions"].add(active)
                metal = [(c, r) for c, r in edge_owners if r in metals]
                if not metal:
                    if {regions[r]["material"] for _, r in edge_owners} == {"Si", "SiO2"}:
                        internal_gates.add(edge)
                    continue
                cell, region = metal[0]
            elif len(edge_owners) == 1:
                cell, region = edge_owners[0]
            else:
                raise ValueError(f"contact {name} has no mesh edge")
            if region in metals:
                previous = terminals.setdefault(component[cell], name)
                if previous != name:
                    raise ValueError(f"conductor component shorts {previous} to {name}")
            else:
                contacts[name]["edges"].add(edge)
                contacts[name]["regions"].add(region)
    if set(terminals) != set(component.values()):
        raise ValueError("floating conductor components require an explicit charge model")

    blocking = defaultdict(set)
    for edge, edge_owners in owners.items():
        if len(edge_owners) != 2:
            continue
        (cell, metal), (_, active) = sorted(edge_owners, key=lambda item: item[1] not in metals)
        if metal not in metals or active in metals:
            continue
        terminal = terminals[component[cell]]
        if regions[active]["material"] in semiconductors:
            contacts[terminal]["edges"].add(edge)
            contacts[terminal]["regions"].add(active)
        else:
            for node in edge:
                blocking[node].add((terminal, metal, active))

    external_nodes = {}
    for name, contact in contacts.items():
        if not contact["edges"]:
            raise ValueError(f"contact {name} has no active boundary edges after metal reduction")
        is_ohmic = {regions[r]["material"] in semiconductors for r in contact["regions"]}
        if len(is_ohmic) != 1:
            raise ValueError(f"contact {name} mixes Ohmic and dielectric edges")
        for edge in contact["edges"]:
            for node in edge:
                if external_nodes.setdefault(node, name) != name:
                    raise ValueError(f"distinct contacts share active node {node}")

    groups = defaultdict(lambda: {"nodes": set(), "regions": set()})
    for node, incident in sorted(blocking.items()):
        names = {entry[0] for entry in incident}
        if len(names) != 1:
            raise ValueError(f"different metal terminals share blocking node {node}")
        terminal, = names
        if node in external_nodes:
            if external_nodes[node] != terminal:
                raise ValueError(f"conductor {terminal} overlaps another contact at node {node}")
            continue  # The same terminal's Ohmic condition takes precedence at the corner.
        candidates = {r for _, r, _ in incident}
        functions = {work_functions[regions[r]["material"]] for r in candidates}
        if len(functions) > 1 and any(regions[r]["name"] not in rank for r in candidates):
            raise ValueError(f"different work functions at node {node} need a complete corner priority")
        selected = max(sorted(candidates), key=lambda r: rank.get(regions[r]["name"], -1))
        work = work_functions[regions[selected]["material"]]
        groups[terminal, work]["nodes"].add(node)
        groups[terminal, work]["regions"].update(a for _, _, a in incident)

    cells = [c for c in model["triangles"] if c["region_id"] not in metals]
    active_nodes = sorted({node for c in cells for node in c["node_ids"]})
    node_map = {old: new for new, old in enumerate(active_nodes)}
    region_map = {r["id"]: i for i, r in enumerate(r for r in regions if r["id"] not in metals)}
    active_regions = [dict(regions[old], id=new, cell_ids=[]) for old, new in region_map.items()]
    active_cells = []
    for cell in cells:
        r = region_map[cell["region_id"]]
        active_regions[r]["cell_ids"].append(len(active_cells))
        active_cells.append(dict(cell, id=len(active_cells), region_id=r, node_ids=[node_map[n] for n in cell["node_ids"]]))
    active_contacts = []
    for name, contact in contacts.items():
        edges = sorted(contact["edges"])
        active_contacts.append({"name": name, "edge_node_ids": [[node_map[n] for n in edge] for edge in edges],
                                "node_ids": sorted({node_map[n] for edge in edges for n in edge}),
                                "adjacent_regions": {region_map[r] for r in contact["regions"]}})
    aliases = []
    for index, ((terminal, work), group) in enumerate(sorted(groups.items())):
        name = f"__ideal_metal_{index}"
        if name in contacts:
            raise ValueError(f"synthetic metal boundary name {name} is already in use")
        active_contacts.append({"name": name, "edge_node_ids": [],
                                "node_ids": sorted(node_map[n] for n in group["nodes"]),
                                "adjacent_regions": {region_map[r] for r in group["regions"]}})
        aliases.append({"name": name, "terminal": terminal, "work_function_eV": float(work),
                        "decimal_work_function_eV": str(work)})
    interfaces = []
    for item in model.get("interfaces", []):
        if not (set(item["adjacent_regions"]) & metals):
            interfaces.append(dict(item, node_ids=[node_map[n] for n in item["node_ids"]],
                                   edge_node_ids=[[node_map[n] for n in edge] for edge in item["edge_node_ids"]],
                                   adjacent_regions={region_map[r] for r in item["adjacent_regions"]}))
    reduced = dict(model, coords={new: model["coords"][old] for old, new in node_map.items()},
                   triangles=active_cells, regions=active_regions, contacts=active_contacts,
                   interfaces=interfaces, by_kind=dict(model["by_kind"], triangle=len(active_cells)),
                   doping=[dict(row, node_id=node_map[row["node_id"]]) for row in model["doping"]
                           if row["node_id"] in node_map])
    # Preserve the eliminated conductor's geometric contribution to the
    # postprocessor, without assigning potential DOFs or doping to its nodes.
    omitted = sorted({n for c in model["triangles"] if c["region_id"] in metals
                      for n in c["node_ids"]} - node_map.keys())
    full_map = dict(node_map)
    full_map.update({n: len(node_map) + i for i, n in enumerate(omitted)})
    reduced["field_geometry"] = {
        "extra_nodes": [list(model["coords"][n]) for n in omitted],
        "extra_triangles": [[full_map[n] for n in c["node_ids"]]
                            for c in model["triangles"] if c["region_id"] in metals],
    }
    if model.get("coordinate_literals") is not None:
        reduced["coordinate_literals"] = {new: model["coordinate_literals"][old] for old, new in node_map.items()}
    summary = {"model": "equipotential", "removed_cells": len(metal_cells),
               "terminals": sorted(terminals.values()), "blocking_contacts": aliases}
    gates = [name for name, contact in contacts.items()
             if contact["edges"] and contact["edges"] <= internal_gates]
    if gates:
        summary["semiconductor_gate_contacts"] = gates
    return reduced, summary
