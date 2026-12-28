"""Build a regional TDR snapshot from Vela's accepted field output."""
from collections import defaultdict
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from ..vtu import read_numeric_array, regional_scalars
from .support import RunError


def _mesh_geometry(work, qualification, *, device_partition=False):
    mesh = json.loads((work / "mesh.json").read_text(encoding="utf-8"))
    source = qualification["source"]["format"]
    # With metal reduction the VTU describes only the device partition.
    # Build it from its own ordered mesh and retain all snapshot consistency checks.
    if source != "dfise" and not device_partition:
        inventory_path = work / "tdr_export" / "plot_inventory.json"
        geometry = json.loads(inventory_path.read_text(encoding="utf-8"))["geometry"]
        scale = qualification["coordinate_unit"]["applied_scale_to_um"]
        geometry["vertices"] = [[x * scale, y * scale] for x, y in geometry["vertices"]]
        # Some old input archives omit the bulk attributes on their boundaries.
        owners = {}
        for region in geometry["regions"]:
            for a, b, c in region["triangles"]:
                for edge in ((a, b), (b, c), (c, a)):
                    owners.setdefault(tuple(sorted(edge)), set()).add(region["index"])
        for region in geometry["regions"]:
            if region["type"] in (1, 2) and not region["adjacent_regions"]:
                candidates = {owner for edge in region["edges"]
                              for owner in owners.get(tuple(sorted(edge)), ())}
                region["adjacent_regions"] = sorted(candidates)[:1] if region["type"] == 1 else sorted(candidates)
        return mesh, geometry

    names = {region["name"]: region["id"] for region in mesh["regions"]}
    source_materials = {region["name"]: region.get("source_material", region["material"])
                        for region in qualification["regions"]}
    regions = []
    for region in mesh["regions"]:
        triangles = [mesh["triangles"][i]["node_ids"] for i in region["cell_ids"]]
        regions.append({"name": region["name"], "type": 0, "index": region["id"],
                        "material": source_materials[region["name"]], "triangles": triangles,
                        "edges": [], "points": [], "adjacent_regions": []})
    for kind, boundaries in ((1, mesh["contacts"]), (2, mesh.get("interfaces", []))):
        for boundary in boundaries:
            edges = boundary["edge_node_ids"]
            edge_nodes = {node for edge in edges for node in edge}
            adjacent = ([boundary["region_id"]] if kind == 1
                        else [names[name] for name in boundary["adjacent_regions"]])
            regions.append({"name": boundary["name"], "type": kind, "index": len(regions),
                            "triangles": [], "edges": edges,
                            "points": sorted(set(boundary["node_ids"]) - edge_nodes),
                            "adjacent_regions": adjacent})
    return mesh, {"vertices": [[node["x"], node["y"]] for node in mesh["nodes"]],
                  "regions": regions}


def _snapshot(path, work, qualification, *, imported_geometry=None):
    if imported_geometry is None:
        mesh, geometry = _mesh_geometry(work, qualification)
    else:
        mesh = json.loads((work / "mesh.json").read_text(encoding="utf-8"))
        geometry = imported_geometry
    document = ET.parse(path).getroot()
    piece, = document.findall("./UnstructuredGrid/Piece")
    vertices = geometry["vertices"]
    points = read_numeric_array(piece.find("Points/DataArray"), document)
    if (len(points) != 3 * len(vertices) or any(points[2::3]) or
            any(not math.isclose(points[3 * i + axis], value, rel_tol=1e-13, abs_tol=1e-13)
                for i, vertex in enumerate(vertices) for axis, value in enumerate(vertex))):
        raise ValueError("TDR geometry and VTU have different ordered vertices")

    def cells(name):
        return read_numeric_array(piece.find(f'Cells/DataArray[@Name="{name}"]'), document)

    connectivity = cells("connectivity")
    offsets = cells("offsets")
    types = cells("types")
    tags = read_numeric_array(piece.find('CellData/DataArray[@Name="region_id"]'), document)
    if (len(offsets) != len(types) or len(tags) != len(types) or
            len(connectivity) != 3 * len(types) or
            any(kind != 5 or off != 3 * i for i, (kind, off) in enumerate(zip(types, offsets), 1))):
        raise ValueError("expected a 2-D triangular VTU with material region IDs")

    material_names = {region["id"]: region["name"] for region in mesh["regions"]}
    actual = defaultdict(list)
    for i, tag in enumerate(tags):
        actual[material_names[tag]].append(tuple(sorted(connectivity[3 * i:3 * i + 3])))
    expected = {region["name"]: sorted(tuple(sorted(tri)) for tri in region["triangles"])
                for region in geometry["regions"] if region["type"] == 0}
    if expected != {name: sorted(triangles) for name, triangles in actual.items()}:
        raise ValueError("TDR geometry and VTU have different regional triangle connectivity")

    units = {a.get("Name")[5:]: bytes(map(int, (a.text or "").split())).rstrip(b"\0").decode("ascii")
             for a in document.findall(".//FieldData/DataArray")
             if a.get("Name", "").startswith("Unit:") and a.get("type") == "String"}
    region_nodes = {region["index"]: sorted({node for tri in region["triangles"] for node in tri})
                    for region in geometry["regions"] if region["type"] == 0}
    fields = []
    by_name = {r["name"]: r["index"] for r in geometry["regions"] if r["type"] == 0}
    regional = regional_scalars(document, mesh, units)
    for name, (unit, regions) in regional.items():
        for tag, values in regions.items():
            region = by_name[material_names[tag]]
            nodes = region_nodes[region]
            if list(values) != nodes:
                raise ValueError(f"Regional field {name} differs from TDR geometry")
            fields.append({"name": name, "unit": unit, "region": region, "count": len(nodes),
                           "components": 1, "values": list(values.values())})
    for field in piece.findall("PointData/DataArray"):
        name = field.attrib["Name"]
        if name in regional:
            continue  # Region-specific TDR datasets already contain all defined sides.
        values = read_numeric_array(field, document)
        components = int(field.get("NumberOfComponents", "1"))
        if (len(values) != len(vertices) * components or components not in (1, 2, 3)
                or (components == 3 and any(values[2::3]))):
            raise ValueError(f"invalid 2-D nodal field {name!r}")
        # Accept generation snapshots from the original extended80 writer.
        unit = "cm^-3*s^-1" if units[name] == "cm^-3 s^-1" else units[name]
        dimension = min(2, components)
        for region, nodes in region_nodes.items():
            fields.append({"name": name, "unit": unit, "region": region,
                           "count": len(nodes), "components": dimension,
                           "values": [values[i * components + j] for i in nodes for j in range(dimension)]})
    return {**geometry, "fields": fields}


def write_final_tdr(path, work, qualification, exporter, target, interrupted, format_name, *, imported_geometry=None):
    """Write beside the destination, then publish only after the native writer closes."""
    try:
        data = _snapshot(path, work, qualification, imported_geometry=imported_geometry)
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".tdr-", dir=target.parent) as folder:
            temporary = Path(folder)
            (temporary / "snapshot.json").write_text(json.dumps(data, allow_nan=False), encoding="utf-8")
            proc = subprocess.run([*exporter, f"--write-{format_name}-tdr", "snapshot.json", "result.tdr"],
                                  cwd=temporary, capture_output=True, encoding="utf-8", errors="replace")
            if proc.returncode:
                raise ValueError(proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else
                                 f"native writer exited with {proc.returncode}")
            if interrupted():
                raise RunError("E801", "Interrupted while writing TDR; partial outputs kept")
            result = temporary / "result.tdr"
            digest = hashlib.sha256()
            with result.open("rb") as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(block)
            os.replace(result, target)
            return digest.hexdigest()
    except (OSError, ET.ParseError, ValueError, TypeError, KeyError) as error:
        raise RunError("E602", f"Cannot publish final TDR '{target.name}': {error}") from error
