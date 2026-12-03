"""Read the published curve and final two-dimensional Tri3 field."""
from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import numpy as np

from vela_sdevice.output_metadata import accepted_records
from vela_sdevice.plt import read_plt_document
from vela_sdevice.vtu import read_numeric_array


FIELDS = {
    "ElectrostaticPotential": "Potential",
    "ElectricField": "Electric field magnitude",
    "eDensity": "Electron density",
    "hDensity": "Hole density",
    "DopingConcentration": "Net doping",
}


@dataclass
class Field:
    points: np.ndarray
    triangles: np.ndarray
    quantities: dict[str, np.ndarray]
    metadata: dict
    region_ids: np.ndarray | None = None
    region_labels: dict | None = None
    plot_node_ids: np.ndarray | None = None
    plot_triangles: np.ndarray | None = None


def read_region_labels(mesh_path):
    if mesh_path is None:
        return {}
    try:
        with mesh_path.open(encoding="utf-8") as source:
            regions = json.load(source)["regions"]
        return {int(region["id"]): (region["name"], region["material"]) for region in regions}
    except (OSError, ValueError, KeyError, TypeError):
        return {}


def triangle_edges(triangles, region_ids):
    """Return unique edges, edge indices for each cell, and domain/interface flags."""
    cell_nodes = np.sort(triangles, axis=1)
    pairs = cell_nodes[:, ((0, 1), (0, 2), (1, 2))]
    edges, indices, counts = np.unique(pairs.reshape(-1, 2), axis=0,
                                       return_inverse=True, return_counts=True)
    indices = indices.reshape(-1)
    boundaries = counts == 1
    if region_ids is not None:
        edge_regions = np.repeat(region_ids, 3)
        lowest = np.full(len(edges), region_ids.max(), dtype=region_ids.dtype)
        highest = np.full(len(edges), region_ids.min(), dtype=region_ids.dtype)
        np.minimum.at(lowest, indices, edge_regions)
        np.maximum.at(highest, indices, edge_regions)
        boundaries |= lowest != highest
    return edges, indices.reshape(-1, 3), boundaries


def visible_edges(cell_edges, visible_cells, edge_count):
    visible = np.zeros(edge_count, dtype=bool)
    visible[cell_edges[visible_cells]] = True
    return visible


def read_curve(path, voltage="inner"):
    _, rows = read_plt_curve(path)
    return terminal_points(rows, "Anode", voltage)


def read_plt_curve(path):
    return read_plt_document(path.read_text(encoding="utf-8"))


def terminal_points(rows, terminal, voltage):
    column = f"{voltage}_voltage_V"
    return [(row[terminal].get(column), row[terminal]["total_current_A_per_um"])
            for row in rows]


def read_stage_curves(work, stages, voltage="inner"):
    """Keep separate swept terminals and bias axes for multistage decks."""
    curves = []
    column = f"{voltage}_voltage_V"
    for index, stage in enumerate(stages, 1):
        if "csv" not in stage:
            continue
        rows = accepted_records(work / stage["csv"])
        if not rows:
            continue
        sweep = stage.get("sweep") or {}
        terminal = sweep.get("contact") or rows[0]["current_contact"]
        # Equilibrium rows can omit voltage columns because the contacts are fixed.
        fixed_voltage = None
        if stage.get("kind") == "equilibrium" and not sweep:
            fixed_voltage = (stage.get("electrode_voltages_goal_V") or {}).get(terminal)
        points = []
        for row in rows:
            current = row.get(f"contact_{terminal}_total_A_per_um")
            if not current and row["current_contact"] == terminal:
                current = row.get("current_total_A_per_um")
            if current:
                value = row.get(column)
                if value in (None, ""):
                    value = row.get("bias_V") if voltage == "outer" else fixed_voltage
                points.append((float(value) if value not in (None, "") else None, float(current)))
        if points:
            curves.append((index, terminal, points))
    return curves


def display_coordinates(points, quarter_turns):
    x, y = points[:, :2].T
    if quarter_turns == 0:
        return x, y
    if quarter_turns == 1:
        return -y, x
    if quarter_turns == 2:
        return -x, -y
    return y, -x


def read_field(path):
    try:
        vtk_file = ET.parse(path).getroot()
    except ET.ParseError as error:
        raise ValueError("Incomplete or invalid VTU file") from error
    grid = vtk_file.find("UnstructuredGrid")
    pieces = grid.findall("Piece") if grid is not None else []
    if not pieces:
        raise ValueError("VTU is missing UnstructuredGrid/Piece")
    if len(pieces) != 1:
        raise ValueError("Expected a single-piece VTU mesh")
    piece = pieces[0]
    point_array = piece.find("Points/DataArray")
    coordinates = read_numeric_array(point_array, vtk_file)
    if point_array.get("NumberOfComponents", "3") != "3":
        raise ValueError("Expected three VTU coordinate components")
    points = np.asarray(coordinates).reshape(-1, 3)
    if len(points) != int(piece.get("NumberOfPoints", len(points))):
        raise ValueError("VTU point count mismatch")

    def read_integers(node, name):
        values = np.asarray(read_numeric_array(node, vtk_file))
        if values.dtype.kind not in "iu" or node.get("NumberOfComponents", "1") != "1":
            raise ValueError(f"Expected a scalar integer VTU array: {name}")
        return values

    def read_cells(name):
        return read_integers(piece.find(f"Cells/DataArray[@Name='{name}']"), name)

    types = read_cells("types")
    if not len(types) or not np.all(types == 5):
        raise ValueError("Expected a 2D Tri3 mesh")
    if len(types) != int(piece.get("NumberOfCells", len(types))):
        raise ValueError("VTU cell count mismatch")
    offsets = read_cells("offsets")
    if not np.array_equal(offsets, 3 * np.arange(1, len(types) + 1)):
        raise ValueError("Invalid VTU triangle offsets")
    connectivity = read_cells("connectivity")
    if len(connectivity) != 3 * len(types) or connectivity.min() < 0 or connectivity.max() >= len(points):
        raise ValueError("Invalid VTU triangle connectivity")
    triangles = connectivity.reshape(-1, 3)

    region_ids = None
    region_array = piece.find("CellData/DataArray[@Name='region_id']")
    if region_array is not None:
        region_ids = read_integers(region_array, "region_id")
        if len(region_ids) != len(types):
            raise ValueError("VTU cell data length mismatch: region_id")

    data = piece.find("PointData")
    quantities = {}
    if data is not None:
        arrays = {item.attrib["Name"]: item for item in data.findall("DataArray") if item.get("Name")}
        for name in dict.fromkeys((*FIELDS, *arrays)):
            if name not in arrays:
                continue
            item = arrays[name]
            values = np.asarray(read_numeric_array(item, vtk_file))
            components = int(item.get("NumberOfComponents", "1"))
            if components in (2, 3):
                values = np.linalg.norm(values.reshape(-1, components), axis=1)
            elif components != 1:
                continue
            if len(values) != len(points):
                raise ValueError(f"VTU point data length mismatch: {name}")
            quantities[name] = values
    metadata = {}
    for item in grid.findall("FieldData/DataArray"):
        name = item.get("Name")
        if name is None:
            continue
        if item.get("type") == "String" and item.get("format", "ascii") == "ascii":
            encoded = bytes(int(value) for value in (item.text or "").split())
            metadata[name] = encoded.rstrip(b"\0").decode("utf-8")
        else:
            values = read_numeric_array(item, vtk_file)
            if len(values) == 1:
                metadata[name] = values[0]
    return Field(points, triangles, quantities, metadata, region_ids)


def read_tdr_field(path, launcher):
    name = "sentaurus_import.exe" if os.name == "nt" else "sentaurus_import"
    directory = launcher.parent
    importer = next((p for p in (directory / "bin" / name, directory / name) if p.is_file()), None)
    if importer is None:
        raise ValueError("Cannot find sentaurus_import beside the solver")
    with TemporaryDirectory(prefix="sds-tdr-") as scratch:
        values_file = Path(scratch) / "fields.json"
        try:
            result = subprocess.run(
                [str(importer), "--tdr", str(path), "--field-values-json", str(values_file)],
                stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, encoding="utf-8", errors="replace",
                creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0, timeout=60,
            )
        except subprocess.TimeoutExpired as error:
            raise ValueError("Timed out reading TDR") from error
        if result.returncode:
            raise ValueError(result.stderr.strip() or f"sentaurus_import exited with {result.returncode}")
        document = json.loads(values_file.read_text(encoding="utf-8"))
    return tdr_inventory_field(document)


def tdr_inventory_field(document):
    """Use regional nodes for cloud colours and original nodes for mesh edges."""
    if document.get("coordinate_unit") != "um":
        raise ValueError("Expected micrometre TDR coordinates")
    geometry = document["geometry"]
    points = np.asarray(geometry["vertices"], dtype=float)
    region_nodes, labels = {}, {}
    triangles, plot_triangles, region_ids, plot_nodes = [], [], [], []
    start = 0
    for region in geometry["regions"]:
        if not region["triangles"]:
            continue
        region_id = region["index"]
        cells = np.asarray(region["triangles"], dtype=int)
        nodes, inverse = np.unique(cells, return_inverse=True)
        if nodes.min() < 0 or nodes.max() >= len(points):
            raise ValueError("Invalid TDR triangle connectivity")
        triangles.append(cells)
        plot_triangles.append(inverse.reshape(cells.shape) + start)
        region_ids.append(np.full(len(cells), region_id))
        plot_nodes.append(nodes)
        region_nodes[region_id] = slice(start, start + len(nodes))
        labels[region_id] = region["name"], region["material"]
        start += len(nodes)
    if not triangles:
        raise ValueError("Expected a 2D Tri3 TDR mesh")

    quantities, metadata = {}, {}
    for array in document["fields"]:
        region = region_nodes.get(array["region"])
        components = array["components"]
        if region is None or components not in (1, 2, 3):
            continue
        name, unit = array["name"], array["unit"]
        raw = np.asarray(array["raw_values"], dtype=float)
        if raw.size != (region.stop - region.start) * components:
            raise ValueError(f"TDR nodal array length mismatch: {name}")
        if components != 1:
            raw = np.linalg.norm(raw.reshape(-1, components), axis=1)
        unit_key = f"Unit:{name}"
        if name not in quantities:
            quantities[name] = np.full(start, np.nan)
            metadata[unit_key] = unit
        elif metadata[unit_key] != unit:
            raise ValueError(f"TDR field has inconsistent units across regions: {name}")
        quantities[name][region] = raw
    return Field(points, np.concatenate(triangles), quantities, metadata, np.concatenate(region_ids),
                 labels, np.concatenate(plot_nodes), np.concatenate(plot_triangles))
