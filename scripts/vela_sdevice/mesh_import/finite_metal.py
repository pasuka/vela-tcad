"""Input contract for finite conductivity on the original 2-D mesh."""
from collections import Counter, defaultdict
from decimal import Decimal


_DIELECTRICS = {"SiO2", "Nitride", "Si3N4"}
_PARAMETERS = ("resistivity_273K_ohm_cm", "temperature_coefficient_per_K",
               "temperature_coefficient2_per_K2", "work_function_eV")


def _parameters(specification, regions, semiconductors):
    if set(specification) - {"materials", "corner_priority"} or not isinstance(specification.get("materials"), dict):
        raise ValueError("expected an object with a materials map")
    priority = specification.get("corner_priority", [])
    if (not isinstance(priority, list) or not all(isinstance(name, str) for name in priority)
            or len(set(priority)) != len(priority)):
        raise ValueError("corner_priority must contain unique region names")
    unknown = set(priority) - {r["name"] for r in regions.values()}
    if unknown:
        raise ValueError(f"corner_priority regions not present in mesh: {sorted(unknown)}")
    configured = specification["materials"]
    present = {r["material"] for r in regions.values()} - semiconductors - _DIELECTRICS
    if not present:
        raise ValueError("mesh has no supported explicit conductor regions")
    for region in regions.values():
        material = region["material"]
        if material in present and material not in configured:
            raise ValueError(f"region {region['name']} ({material}) has no conductor parameters")
    if set(configured) - present:
        raise ValueError(f"conductor parameters unused by mesh: {sorted(set(configured) - present)}")
    result = {}
    for material, fields in configured.items():
        if (not isinstance(fields, dict) or set(fields) != {*_PARAMETERS, "sources"}
                or not isinstance(fields["sources"], dict) or set(fields["sources"]) != set(_PARAMETERS)):
            raise ValueError(f"{material} requires {_PARAMETERS} and a source for each parameter")
        result[material] = {"sources": fields["sources"]}
        for key in _PARAMETERS:
            number = Decimal(getattr(fields[key], "literal", str(fields[key])))
            source = fields["sources"][key]
            if not number.is_finite() or (key in {_PARAMETERS[0], _PARAMETERS[3]} and number <= 0):
                raise ValueError(f"invalid {material}.{key}: {fields[key]}")
            if not isinstance(source, str) or not source.strip():
                raise ValueError(f"missing source for {material}.{key}")
            result[material][key] = str(number)
    return result


def qualify(model, specification, semiconductors):
    regions = {region["id"]: region for region in model["regions"]}
    parameters = _parameters(specification, regions, semiconductors)
    metals = {i for i, region in regions.items() if region["material"] in parameters}
    cells = {cell["id"]: cell for cell in model["triangles"]}
    metal_cells = {i for i, cell in cells.items() if cell["region_id"] in metals}
    owners = defaultdict(list)
    for i, cell in cells.items():
        a, b, c = cell["node_ids"]
        for start, end in ((a, b), (b, c), (c, a)):
            owners[tuple(sorted((start, end)))].append((i, start, end))
    neighbors = defaultdict(list)
    for edge, sides in owners.items():
        if len(sides) > 2:
            raise ValueError(f"non-manifold edge {edge}, cells {[side[0] for side in sides]}")
        if len(sides) == 2 and all(side[0] in metal_cells for side in sides):
            first, second = (side[0] for side in sides)
            neighbors[first].append(second)
            neighbors[second].append(first)
    assignments = {}
    components = []
    node_components = {}
    for start in sorted(metal_cells):
        if start in assignments:
            continue
        index = len(components)
        assignments[start] = index
        pending = [start]
        members, nodes = [], set()
        while pending:
            i = pending.pop()
            members.append(i)
            nodes.update(cells[i]["node_ids"])
            for neighbor in neighbors[i]:
                if neighbor not in assignments:
                    assignments[neighbor] = index
                    pending.append(neighbor)
        for node in nodes:
            other = node_components.setdefault(node, index)
            if other != index:
                raise ValueError(f"conductors {other} and {index} meet only at vertex {node}")
        components.append({"id": index, "cell_ids": sorted(members), "node_ids": sorted(nodes),
                           "region_ids": sorted({cells[i]["region_id"] for i in members})})

    pads = {}
    pad_terminals = defaultdict(set)
    for contact in model["contacts"]:
        for a, b in contact["edge_node_ids"]:
            edge = tuple(sorted((a, b)))
            sides = owners.get(edge, [])
            conductor = [side[0] for side in sides if side[0] in metal_cells]
            if not conductor:
                continue
            name = contact["name"]
            if len(sides) != 1 or edge in pads:
                region = regions[cells[conductor[0]]["region_id"]]["name"]
                raise ValueError(f"contact {name} has ambiguous conductor edge {edge} in {region}")
            pads[edge] = name
            pad_terminals[assignments[conductor[0]]].add(name)
    for component in components:
        names = [regions[i]["name"] for i in component["region_ids"]]
        terminals = sorted(pad_terminals[component["id"]])
        if len(terminals) != 1:
            raise ValueError(f"component {names} needs one terminal, got {terminals}; first cell {component['cell_ids'][0]}")
        component["terminal"] = terminals[0]

    faces = []
    for edge, sides in sorted(owners.items()):
        metal_sides = [side for side in sides if side[0] in metal_cells]
        if not metal_sides:
            continue
        cell, a, b = metal_sides[0]
        region = cells[cell]["region_id"]
        entry = {"nodes": [a, b], "cell": cell, "region": region,
                 "component": assignments[cell]}
        if len(sides) == 1:
            entry["kind"] = "pad" if edge in pads else "insulated_exterior"
            if edge in pads:
                entry["terminal"] = pads[edge]
        else:
            other = next(side[0] for side in sides if side[0] != cell)
            other_region = cells[other]["region_id"]
            if region == other_region:
                continue
            if len(metal_sides) == 2:
                entry["kind"] = "metal_metal"
            elif regions[other_region]["material"] in semiconductors:
                entry["kind"] = "metal_semiconductor"
            else:
                entry["kind"] = "metal_dielectric"
            entry.update(other_cell=other, other_region=other_region)
        faces.append(entry)
    metal_regions = [{"id": i, "name": regions[i]["name"], "material": regions[i]["material"],
                      "parameters": parameters[regions[i]["material"]]} for i in sorted(metals)]
    return {"schema": "vela.finite_metal.v1", "node_id_basis": "source_vertex",
            "cell_id_basis": "mesh_cell_with_region_local_source_ordinal",
            "source_cells": [{"cell": i, "region": r["name"], "ordinal": ordinal}
                             for r in regions.values() for ordinal, i in enumerate(r["cell_ids"])
                             if i in metal_cells],
            "regions": metal_regions, "components": components, "faces": faces,
            "counts": {"regions": len(metals), "components": len(components), "nodes": len(node_components),
                       "cells": len(metal_cells), "faces": dict(Counter(face["kind"] for face in faces))}}


def solver_layout(report, full_mesh, device_mesh, temperature_K):
    """Join the retained metal mesh to the semiconductor/dielectric matrix mesh."""
    full_nodes = {n["id"]: n for n in full_mesh["nodes"]}
    full_triangles = {t["id"]: t for t in full_mesh["triangles"]}
    metal_cells = {entry["cell"] for entry in report["source_cells"]}
    active_nodes = sorted({n for i, cell in full_triangles.items() if i not in metal_cells
                           for n in cell["node_ids"]})
    if len(active_nodes) != len(device_mesh["nodes"]):
        raise ValueError("device and native metal mesh vertex counts disagree")
    device_by_source = {}
    for source, node in zip(active_nodes, device_mesh["nodes"]):
        if (node["x"], node["y"]) != (full_nodes[source]["x"], full_nodes[source]["y"]):
            raise ValueError(f"device mesh vertex {node['id']} differs from source vertex {source}")
        device_by_source[source] = node["id"]
    active_cells = [cell for i, cell in full_triangles.items() if i not in metal_cells]
    if len(active_cells) != len(device_mesh["triangles"]):
        raise ValueError("device and native metal meshes have different active cell counts")
    for native, projected in zip(active_cells, device_mesh["triangles"]):
        if [device_by_source[n] for n in native["node_ids"]] != projected["node_ids"]:
            raise ValueError(f"device triangle {projected['id']} differs from native triangle {native['id']}")

    nodes = sorted({n for component in report["components"] for n in component["node_ids"]})
    metal_by_source = {node: i for i, node in enumerate(nodes)}
    temperature = Decimal(str(temperature_K))
    delta = temperature - 273
    resistivity = {}
    for region in report["regions"]:
        p = region["parameters"]
        value = Decimal(p[_PARAMETERS[0]]) * (1 + delta * (
            Decimal(p[_PARAMETERS[1]]) + delta * Decimal(p[_PARAMETERS[2]])))
        if not temperature.is_finite() or temperature <= 0 or not value.is_finite() or value <= 0:
            raise ValueError(f"invalid resistivity at {temperature} K in region {region['name']}")
        resistivity[region["id"]] = str(value)
    triangles = [{"nodes": [metal_by_source[n] for n in cell["node_ids"]],
                  "resistivity_ohm_cm": resistivity[cell["region_id"]]}
                 for i, cell in full_triangles.items() if i in metal_cells]

    pads, interface = {}, {}
    for face in report["faces"]:
        if face["kind"] == "pad":
            for n in face["nodes"]:
                terminal = pads.setdefault(metal_by_source[n], face["terminal"])
                if terminal != face["terminal"]:
                    raise ValueError(f"conflicting pads at source vertex {n}")
        if face["kind"] in {"metal_semiconductor", "metal_dielectric"}:
            for n in face["nodes"]:
                key = (device_by_source[n], metal_by_source[n])
                interface[key] = interface.get(key, False) or face["kind"] == "metal_semiconductor"
    return {"schema": "vela.finite_metal_solver_layout.v1",
            "temperature_K": str(temperature), "source_vertex_ids": nodes,
            "coordinates_um": [full_nodes[n].get("coordinate_literals",
                               [str(full_nodes[n]["x"]), str(full_nodes[n]["y"])]) for n in nodes],
            "triangles": triangles, "pads": [{"node": n, "terminal": p} for n, p in sorted(pads.items())],
            "components": [{"terminal": item["terminal"], "id": item["id"],
                            "nodes": [metal_by_source[n] for n in item["node_ids"]]}
                           for item in report["components"]],
            "interface": [{"device_node": i, "metal_node": j, "ohmic": ohmic}
                          for (i, j), ohmic in sorted(interface.items())]}
