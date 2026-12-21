"""Mesh import for ``vela device`` (WP2, contract C2).

Converts the ``File{Grid}`` input into the Vela mesh bundle written next to the
generated decks:

* ``mesh.json``   -- the format read by the C++ ``JsonMeshReader`` (same keys as
  ``scripts/convert_tcad_export.py``: ``nodes[{id,x,y}]``, ``triangles[{id,
  region_id,node_ids}]``, ``regions[{id,name,material,cell_ids}]``,
  ``contacts[{id,name,region_id,node_ids,edge_node_ids}]``; coordinates in um);
* ``doping.csv``  -- ``node_id,donors_cm3,acceptors_cm3``;
* ``mesh_qualification.json`` -- contract C2 report
  (``schemas/vela.mesh_qualification.v1.schema.json``).

Two input paths:

* DF-ISE ``.grd`` + sibling ``.dat`` (pure Python, reuses ``parse_grd`` /
  ``parse_dat`` from ``scripts/compare_sentaurus_tdr_tdx.py``).  Elements are
  edge-indexed; triangles are rebuilt as counter-clockwise node triples,
  ``material=Contact`` regions become contacts. ``material=Interface`` line
  regions are retained as optional ``mesh.json.interfaces`` boundary metadata
  with two adjacent volume regions. TDX may also list the vertices of these
  lines as point elements in the same interface region.
  Quadrilaterals and 3-D
  elements are rejected (E402) -- no deterministic split is attempted in
  stage 1. Doping datasets can be global or use TDX single-region validity with
  values in ascending global vertex ID order within each region.
* Sentaurus ``.tdr`` through the external ``sentaurus_import`` executable
  (``--tdr <file> --export-dir <dir>``), whose CSV export is converted with the
  same rules as ``convert_tcad_export.load_mesh``.  Without an importer the
  import fails closed (E402).

Material names follow ``src/io/SentaurusTdrReader.cpp``: ``Silicon -> Si``,
``Oxide -> SiO2`` and ``PolySi -> PolySilicon``; other names pass through.
The internal region model retains ``source_material``; solver output uses the
normalized material name.
"""

from __future__ import annotations

import csv
from decimal import Decimal, localcontext
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_SCRIPTS = Path(__file__).resolve().parents[2]
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

from compare_sentaurus_tdr_tdx import iter_dat_datasets, parse_grd  # noqa: E402
from .doping import DopingPolicy

SCHEMA_ID = "vela.mesh_qualification.v1"
MATERIAL_MAP = {"silicon": "Si", "si": "Si", "oxide": "SiO2", "sio2": "SiO2",
                "polysi": "PolySilicon", "polysilicon": "PolySilicon"}
DOPING_COLUMNS = ["node_id", "donors_cm3", "acceptors_cm3"]
PLAUSIBLE_EXTENT_UM = (1e-3, 1e4)
DONOR_DATASETS = ("DonorConcentration", "PhosphorusActiveConcentration", "ArsenicActiveConcentration",
                  "AntimonyActiveConcentration")
ACCEPTOR_DATASETS = ("AcceptorConcentration", "BoronActiveConcentration", "IndiumActiveConcentration")
SEMICONDUCTOR_MATERIALS = {"Si", "PolySilicon", "Germanium", "SiliconGermanium"}

__all__ = ["MeshImportError", "import_grid", "check_electrodes", "find_importer", "SCHEMA_ID"]


class MeshImportError(Exception):
    """Fail-closed import problem carrying the catalogue message id (E114/E304/E402)."""

    def __init__(self, message_id: str, message: str) -> None:
        super().__init__(f"{message_id}: {message}")
        self.message_id = message_id
        self.message = message


def map_material(name: str) -> str:
    return MATERIAL_MAP.get(name.strip().lower(), name.strip())


def find_importer(importer: Optional[str] = None) -> Optional[List[str]]:
    """Resolve the sentaurus_import executable from the launcher or a build directory."""
    candidates: List[Optional[str]] = [importer, os.environ.get("VELA_SENTAURUS_IMPORT")]
    exe = "sentaurus_import.exe" if sys.platform.startswith("win") else "sentaurus_import"
    if binary_dir := os.environ.get("VELA_BIN"):
        candidates.append(str(Path(binary_dir) / exe))
    worktree = Path(__file__).resolve().parents[3]
    for root in (worktree / "build", worktree / "build-release", Path(r"D:\code-repo\vela-tcad\build")):
        candidates.append(str(root / exe))
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return [candidate]
    return None


# --- geometry helpers ------------------------------------------------------------------

def _signed_area(p0, p1, p2) -> float:
    return 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]))


# tan(1e-10 degrees), matching the C++ BoxGeometryBuilder.
_RIGHT_ANGLE_COTANGENT_TOLERANCE = 1.7453292519943296e-12


def _has_obtuse_angle(points):
    for i, (x, y) in enumerate(points):
        a, b = points[(i + 1) % 3], points[(i + 2) % 3]
        ux, uy = a[0] - x, a[1] - y
        vx, vy = b[0] - x, b[1] - y
        cross = abs(ux * vy - uy * vx)
        if cross >= 1.0e-30 and (ux * vx + uy * vy) / cross < -_RIGHT_ANGLE_COTANGENT_TOLERANCE:
            return True
    return False


def _angles_deg(p0, p1, p2) -> List[float]:
    def length(a, b):
        return math.hypot(a[0] - b[0], a[1] - b[1])
    a, b, c = length(p1, p2), length(p0, p2), length(p0, p1)
    def angle(opposite, s1, s2):
        cos_value = (s1 * s1 + s2 * s2 - opposite * opposite) / (2.0 * s1 * s2)
        return math.degrees(math.acos(max(-1.0, min(1.0, cos_value))))
    return [angle(a, b, c), angle(b, a, c), angle(c, a, b)]


def _ccw(node_ids: Sequence[int], coords: Dict[int, Tuple[float, float]]) -> List[int]:
    ids = list(node_ids)
    if _signed_area(coords[ids[0]], coords[ids[1]], coords[ids[2]]) < 0.0:
        ids[1], ids[2] = ids[2], ids[1]
    return ids


# --- DF-ISE path -------------------------------------------------------------------------

def _edge_nodes(ref: int, edges: List[List[int]]) -> Tuple[int, int]:
    if ref >= 0:
        start, end = edges[ref]
    else:
        end, start = edges[-ref - 1]
    return int(start), int(end)


def _triangle_from_edges(record: List[int], edges: List[List[int]]) -> List[int]:
    chain = [_edge_nodes(ref, edges) for ref in record[1:4]]
    nodes = [chain[0][0], chain[0][1]]
    for start, end in chain[1:]:
        if start == nodes[-1] and end not in nodes:
            nodes.append(end)
        elif end == nodes[-1] and start not in nodes:
            nodes.append(start)
    if len(nodes) != 3:
        nodes = sorted({node for pair in chain for node in pair})
        if len(nodes) != 3:
            raise MeshImportError("E402", f"DF-ISE element {record} does not describe a triangle")
    return nodes


def _load_dfise(grd_path: Path, *, decimal_doping: bool = False,
                decimal_coordinates: bool = False, doping_policy=None) -> dict:
    dat_path = grd_path.with_suffix(".dat")
    if not dat_path.is_file():
        raise MeshImportError("E304", f"DF-ISE companion file '{dat_path.name}' not found")
    grid = parse_grd(grd_path, coordinate=str if decimal_coordinates else float)
    vertices = grid["vertices"]
    if not vertices:
        raise MeshImportError("E402", f"no vertices found in '{grd_path.name}'")
    dimension = len(vertices[0])
    if dimension != 2:
        raise MeshImportError("E402", f"grid dimension {dimension} is not 2-D")
    coords = {index: (float(v[0]), float(v[1])) for index, v in enumerate(vertices)}
    edges = grid["edges"]
    elements = grid["elements"]
    by_kind = {"point": 0, "line": 0, "triangle": 0, "quadrilateral": 0, "tetrahedron": 0, "other": 0}
    for record in elements:
        kind = record[0] if record else -1
        key = {0: "point", 1: "line", 2: "triangle", 3: "quadrilateral", 5: "tetrahedron"}.get(kind, "other")
        by_kind[key] += 1
    if by_kind["quadrilateral"] or by_kind["tetrahedron"] or by_kind["other"]:
        raise MeshImportError("E402", "grid contains non-triangle 2-D elements "
                              f"(quadrilaterals={by_kind['quadrilateral']}, tetrahedra={by_kind['tetrahedron']}, "
                              f"other={by_kind['other']}); only triangles are supported")

    triangles: List[dict] = []
    regions: List[dict] = []
    contacts: List[dict] = []
    interfaces: List[dict] = []
    region_names = [name for name in grid["region_blocks"]]
    for name in region_names:
        info = grid["region_blocks"][name]
        element_ids = grid["region_elements"].get(name, [])
        material = str(info.get("material") or "")
        if material.lower() in {"contact", "interface"}:
            node_ids: List[int] = []
            edge_pairs: List[List[int]] = []
            for element_id in element_ids:
                record = elements[element_id]
                if material.lower() == "interface" and record[0] == 0 and len(record) == 2:
                    node_ids.append(record[1])
                    continue
                if record[0] != 1:
                    raise MeshImportError("E402", f"{material.lower()} region '{name}' contains a non-line element")
                if len(record) == 3:
                    pair = [int(record[1]), int(record[2])]
                else:
                    pair = list(_edge_nodes(int(record[1]), edges))
                edge_pairs.append(pair)
                for node in pair:
                    if node not in node_ids:
                        node_ids.append(node)
            target = contacts if material.lower() == "contact" else interfaces
            target.append({"name": name, "node_ids": sorted(set(node_ids)), "edge_node_ids": edge_pairs,
                           "adjacent_regions": set()})
            continue
        region_id = len(regions)
        cell_ids: List[int] = []
        for element_id in element_ids:
            record = elements[element_id]
            if record[0] != 2:
                continue
            node_ids = _ccw(_triangle_from_edges(record, edges), coords)
            cell_id = len(triangles)
            triangles.append({"id": cell_id, "region_id": region_id, "node_ids": node_ids})
            cell_ids.append(cell_id)
        regions.append({"id": region_id, "name": name, "material": map_material(material),
                        "source_material": material, "cell_ids": cell_ids})

    # Index only boundary vertices. Intersect the incident triangles of each
    # edge's endpoints instead of scanning every triangle for every edge.
    incident = {node: set() for boundary in contacts + interfaces
                for edge in boundary["edge_node_ids"] for node in edge}
    for tri in triangles:
        for node in tri["node_ids"]:
            if node in incident:
                incident[node].add(tri["id"])
    for contact in contacts:
        for a, b in contact["edge_node_ids"]:
            adjacent_cells = incident[a] & incident[b]
            if adjacent_cells:
                # Keep the first owning triangle when a contact is shared.
                contact["adjacent_regions"].add(triangles[min(adjacent_cells)]["region_id"])

    for interface in interfaces:
        boundary_nodes = {node for edge in interface["edge_node_ids"] for node in edge}
        if boundary_nodes != set(interface["node_ids"]) or not boundary_nodes:
            raise MeshImportError("E402", f"interface '{interface['name']}' has points outside its edges")
        for a, b in interface["edge_node_ids"]:
            adjacent = {triangles[cell]["region_id"] for cell in incident[a] & incident[b]}
            if len(adjacent) != 2:
                raise MeshImportError("E402", f"interface '{interface['name']}' must separate two volume regions")
            interface["adjacent_regions"].update(adjacent)

    model = {
        "format": "dfise", "coords": coords, "triangles": triangles, "regions": regions,
        "contacts": contacts, "interfaces": interfaces, "by_kind": by_kind,
        "unit_declared": "um", "unit_scale": 1.0,
        "companion": dat_path, "decimal_doping": decimal_doping,
        "coordinate_literals": vertices if decimal_coordinates else None,
    }
    if doping_policy is None or doping_policy.mode == "reported":
        doping, fields, net_only = _read_dfise_doping(
            dat_path, len(coords), regions, triangles, decimal_doping=decimal_doping)
        model.update(doping=doping, source_fields=fields, net_only=net_only)
    else:
        number = Decimal if decimal_doping else float
        records = []
        for name, item in iter_dat_datasets(dat_path, number=number):
            # Process exports use labels such as BActive for the physical
            # BoronActiveConcentration function. Keep the regional validity.
            function = item["function"]
            if function and doping_policy.is_dopant_function(function):
                if name != "NetActive" and name != function and doping_policy.is_candidate(name):
                    raise MeshImportError("E402", f"ambiguous doping dataset {name!r} with function {function!r}")
                name = function
            if doping_policy.is_candidate(name):
                records.append((name, item))
        _resolve_doping(model, records, doping_policy, number(0))
    return model


def _read_dfise_doping(path: Path, vertex_count: int, regions: List[dict], triangles: List[dict],
                      *, decimal_doping: bool = False):
    names = {*DONOR_DATASETS, *ACCEPTOR_DATASETS, "DopingConcentration"}
    records = [(name, item) for name, item in iter_dat_datasets(
        path, number=Decimal if decimal_doping else float) if name in names]
    if not decimal_doping:
        return _merge_dfise_doping(records, vertex_count, regions, triangles, 0.0)
    low, high = 0, 0
    for _, item in records:
        for value in item["values"]:
            if value:
                low = min(low, value.as_tuple().exponent)
                high = max(high, value.adjusted())
    # Retain all input digits through same-sign species sums and net-only splitting.
    with localcontext() as context:
        context.prec = max(1, high - low + len(str(len(records))) + 1)
        return _merge_dfise_doping(records, vertex_count, regions, triangles, Decimal(0))


def _merge_dfise_doping(records, vertex_count, regions, triangles, zero):
    for name, item in records:
        if (item["dimension"] != 1 or item["location"] not in {None, "vertex"} or
                item["count"] != len(item["values"])):
            raise MeshImportError("E402", f"invalid DF-ISE scalar vertex dataset '{name}'")
    unique = dict(records)
    if len(unique) == len(records) and all(len(item["values"]) == vertex_count for item in unique.values()):
        return _doping_from_datasets(unique, list(range(vertex_count)), zero)

    nodes_by_region = {
        region["name"]: sorted({node for cell in region["cell_ids"] for node in triangles[cell]["node_ids"]})
        for region in regions
    }
    regional = {region["name"]: {} for region in regions}
    for name, item in records:
        valid = item["regions"]
        if len(valid) != 1 or valid[0] not in regional:
            raise MeshImportError("E402", f"expected single material region validity for dataset '{name}'")
        region = valid[0]
        if name in regional[region] or len(item["values"]) != len(nodes_by_region[region]):
            raise MeshImportError("E402", f"duplicate or incomplete dataset '{name}' in region '{region}'")
        regional[region][name] = item

    rows = [{"node_id": node, "donors_cm3": zero, "acceptors_cm3": zero} for node in range(vertex_count)]
    assigned = set()
    used = []
    net_only = False
    for region in regions:
        name = region["name"]
        if region["material"] not in SEMICONDUCTOR_MATERIALS:
            continue
        local_rows, fields, local_net_only = _doping_from_datasets(regional[name], nodes_by_region[name], zero)
        used.extend(field for field in fields if field not in used)
        net_only |= local_net_only
        for row in local_rows:
            node = row["node_id"]
            if node in assigned and rows[node] != row:
                raise MeshImportError("E402", f"conflicting region-local doping at shared vertex {node}")
            assigned.add(node)
            rows[node] = row
    if not used:
        raise MeshImportError("E402", "no semiconductor doping dataset found in the DF-ISE data file")
    return rows, used, net_only


def _doping_from_datasets(datasets: dict, node_ids: Sequence[int], zero: float | Decimal = 0.0):
    vertex_count = len(node_ids)
    def values_of(name: str) -> Optional[List[float | Decimal]]:
        return datasets[name]["values"] if name in datasets else None

    donors = [zero] * vertex_count
    acceptors = [zero] * vertex_count
    used: List[str] = []
    for name in DONOR_DATASETS:
        values = values_of(name)
        if values is not None and name != "DonorConcentration" and "DonorConcentration" in datasets:
            continue
        if values is not None:
            donors = [a + b for a, b in zip(donors, values)]
            used.append(name)
    for name in ACCEPTOR_DATASETS:
        values = values_of(name)
        if values is not None and name != "AcceptorConcentration" and "AcceptorConcentration" in datasets:
            continue
        if values is not None:
            acceptors = [a + b for a, b in zip(acceptors, values)]
            used.append(name)
    net_only = False
    if not used:
        net = values_of("DopingConcentration")
        if net is None:
            raise MeshImportError("E402", "no doping dataset (DonorConcentration/AcceptorConcentration/"
                                  "DopingConcentration) found in the DF-ISE data file")
        donors = [max(v, zero) for v in net]
        acceptors = [max(-v, zero) for v in net]
        used = ["DopingConcentration"]
        net_only = True
    rows = [{"node_id": node, "donors_cm3": donors[index], "acceptors_cm3": acceptors[index]}
            for index, node in enumerate(node_ids)]
    return rows, used, net_only


# --- TDR path ------------------------------------------------------------------------------

def _load_tdr(tdr_path: Path, importer: Optional[str], work_dir: Path,
              *, doping_policy=None, decimal_doping=False, decimal_coordinates=False, capture_geometry=False) -> dict:
    command = find_importer(importer)
    if command is None:
        raise MeshImportError("E402", "no sentaurus_import executable available for .tdr grids "
                              "(set VELA_SENTAURUS_IMPORT or build sentaurus_import)")
    export_dir = work_dir / "tdr_export"
    export_dir.mkdir(parents=True, exist_ok=True)
    args = [*command, "--tdr", str(tdr_path), "--export-dir", str(export_dir),
            "--compensated-doping-policy", "reported"]
    if capture_geometry:
        args.extend(("--inventory-json", str(export_dir / "plot_inventory.json")))
    proc = subprocess.run(args, capture_output=True, text=True)
    if proc.returncode != 0:
        raise MeshImportError("E402", f"sentaurus_import failed ({proc.returncode}): {proc.stderr.strip()[:400]}")
    model = _load_export_dir(export_dir)
    if decimal_coordinates:
        model["coordinate_literals"] = {node: [str(Decimal.from_float(value)) for value in xy]
                                        for node, xy in model["coords"].items()}
    if doping_policy is not None and doping_policy.mode != "reported":
        records = _tdr_doping_records(export_dir, model, doping_policy, decimal_doping)
        _resolve_doping(model, records, doping_policy, Decimal(0) if decimal_doping else 0.0)
        model["decimal_doping"] = decimal_doping
    elif decimal_doping:
        # HDF5 geometry and aggregate exporter columns contain binary64
        # source operands. Widen their exact stored values without redoing
        # any arithmetic on the operands in binary64.
        for row in model["doping"]:
            for key in DOPING_COLUMNS[1:]:
                row[key] = Decimal.from_float(row[key])
        model["decimal_doping"] = True
    return model


def _region_nodes(model):
    triangles = model["triangles"]
    return {region["name"]: sorted({node for cell in region["cell_ids"]
                                    for node in triangles[cell]["node_ids"]})
            for region in model["regions"] if region["material"] in SEMICONDUCTOR_MATERIALS}


def _tdr_doping_records(export_dir, model, policy, wide):
    manifest = export_dir / "field_manifest.json"
    if not manifest.is_file():
        raise MeshImportError("E402", "TDR importer lacks field_manifest.json required for Sentaurus doping resolution")
    nodes = _region_nodes(model)
    records = []
    for field in json.loads(manifest.read_text(encoding="utf-8"))["fields"]:
        name, region = field["name"], field.get("region_name")
        # The logarithmic diagnostic is dimensionless and never supplies doping.
        if name == "Log10AbsDopingConcentration" or region not in nodes or not policy.is_candidate(name):
            continue
        if field["support_kind"] != "node" or field["mapping_status"] != "complete" or field["components"] != 1:
            raise MeshImportError("E402", f"TDR doping field '{name}' in region '{region}' is not complete scalar nodal data")
        unit = field.get("unit", "").replace(" ", "")
        if unit not in ("", "cm^-3", "cm-3", "1/cm^3", "cm**-3", "cm^(-3)", "/cm3", "cm<sup>-3</sup>"):
            raise MeshImportError("E402", f"TDR doping field '{name}' in region '{region}' has unsupported unit {unit!r}")
        with (export_dir / "fields" / field["csv_file"]).open(newline="", encoding="utf-8") as handle:
            values = {int(row["node_id"]): float(row["component0"]) for row in csv.DictReader(handle)}
        if any(node not in values for node in nodes[region]):
            raise MeshImportError("E402", f"TDR doping field '{name}' does not cover region '{region}'")
        ordered = [values[node] for node in nodes[region]]
        records.append((name, {"regions": [region], "dimension": 1, "location": "vertex",
                               "count": len(ordered), "values": [Decimal.from_float(v) for v in ordered] if wide else ordered}))
    return records


def _resolve_doping(model, records, policy, zero):
    nodes_by_region = _region_nodes(model)
    used, resolved, region_report = set(), {}, {}
    num_nodes = len(model["coords"])
    for region in model["regions"]:
        name = region["name"]
        if name not in nodes_by_region:
            continue
        nodes = nodes_by_region[name]
        datasets = {}
        for field, record in records:
            if record["regions"] and name not in record["regions"]:
                continue
            values = record["values"]
            if (record["dimension"] != 1 or record["location"] not in (None, "vertex") or
                    record["count"] != len(values) or field in datasets):
                raise MeshImportError("E402", f"invalid or duplicate doping field '{field}' in region '{name}'")
            if len(values) == num_nodes:
                values = [values[node] for node in nodes]
            elif len(values) != len(nodes) or record["regions"] != [name]:
                raise MeshImportError("E402", f"doping field '{field}' does not cover region '{name}'")
            datasets[field] = values
        try:
            pairs, mode, fields = policy.resolve(datasets, nodes, name, region["source_material"], zero)
        except ValueError as error:
            raise MeshImportError("E402", str(error)) from error
        region_report[name] = {"mode": mode, "fields": fields}
        used.update(fields)
        for node, value in zip(nodes, pairs):
            if node in resolved and resolved[node] != value:
                raise MeshImportError("E402", f"conflicting region-local doping at shared vertex {node}")
            resolved[node] = value
    model.update(doping=[dict(node_id=node, donors_cm3=d, acceptors_cm3=a)
                         for node in sorted(model["coords"]) for d, a in [resolved.get(node, (zero, zero))]],
                 source_fields=sorted(used), net_only=any(entry["mode"] == "net_split" for entry in region_report.values()),
                 doping_resolution={"mode": policy.mode, "compute_net": policy.compute_net,
                                    "registry": list(policy.registry_sources), "regions": region_report})


def _load_export_dir(export_dir: Path) -> dict:
    """Convert the sentaurus_import CSV export (nodes/elements/contacts/doping.csv)."""
    def read(name: str) -> List[dict]:
        with (export_dir / name).open(newline="", encoding="utf-8") as handle:
            return list(csv.DictReader(handle))
    coords = {int(r["id"]): (float(r["x_um"]), float(r["y_um"])) for r in read("nodes.csv")}
    triangles: List[dict] = []
    regions: List[dict] = []
    region_index: Dict[str, int] = {}
    for row in read("elements.csv"):
        name = row["region"]
        if name not in region_index:
            region_index[name] = len(regions)
            regions.append({"id": len(regions), "name": name, "material": map_material(row["material"]),
                            "source_material": row["material"], "cell_ids": []})
        node_ids = _ccw([int(row["node0"]), int(row["node1"]), int(row["node2"])], coords)
        cell_id = len(triangles)
        triangles.append({"id": cell_id, "region_id": region_index[name], "node_ids": node_ids})
        regions[region_index[name]]["cell_ids"].append(cell_id)
    contacts: List[dict] = []
    contacts_path = export_dir / "contacts.csv"
    if contacts_path.is_file():
        for row in read("contacts.csv"):
            raw = str(row.get("node_ids", "")).replace("|", ";")
            node_ids = sorted(int(v) for v in raw.split(";") if v.strip())
            pairs = []
            for item in str(row.get("edge_node_ids", "")).replace("|", ";").split(";"):
                if item.strip():
                    pairs.append([int(part) for part in item.split("-")])
            adjacent = {region_index[row["region"]]} if row.get("region") in region_index else set()
            contacts.append({"name": row["name"], "node_ids": node_ids, "edge_node_ids": pairs,
                             "adjacent_regions": adjacent})
    doping_rows = []
    doping_path = export_dir / "doping.csv"
    source_fields = []
    if doping_path.is_file():
        for row in read("doping.csv"):
            doping_rows.append({"node_id": int(row["node_id"]), "donors_cm3": float(row["donors_cm3"]),
                                "acceptors_cm3": float(row["acceptors_cm3"])})
        source_fields = ["DonorConcentration", "AcceptorConcentration"]
    else:
        doping_rows = [{"node_id": i, "donors_cm3": 0.0, "acceptors_cm3": 0.0} for i in sorted(coords)]
    return {
        "format": "tdr", "coords": coords, "triangles": triangles, "regions": regions, "contacts": contacts,
        "by_kind": {"triangle": len(triangles)}, "doping": sorted(doping_rows, key=lambda r: r["node_id"]),
        "source_fields": source_fields, "net_only": False, "unit_declared": "um", "unit_scale": 1.0,
        "companion": None,
    }


# --- outputs ---------------------------------------------------------------------------------

def _sha256(path: Path) -> str:
    import hashlib
    return hashlib.sha256(path.read_bytes()).hexdigest()


def region_interfaces(triangles, regions):
    """Count shared Tri3 edges. A point contact is not an interface."""
    by_id = {r["id"]: r["name"] for r in regions}
    if len(by_id) != len(regions) or len(set(by_id.values())) != len(regions):
        raise MeshImportError("E402", "interface resolution requires unique region IDs and names")
    owners, counts = {}, {}
    for cell in triangles:
        a, b, c = cell["node_ids"]
        region = cell["region_id"]
        for u, v in ((a, b), (b, c), (c, a)):
            edge = (min(u, v), max(u, v))
            if edge not in owners:
                owners[edge] = region
                continue
            other = owners[edge]
            if other is None:
                raise MeshImportError("E402", f"non-manifold edge {edge} has more than two cells")
            owners[edge] = None  # Both sides are occupied, even within one region.
            if other != region:
                pair = tuple(sorted((by_id[region], by_id[other])))
                counts[pair] = counts.get(pair, 0) + 1
    return [{"regions": list(pair), "edges": counts[pair]} for pair in sorted(counts)]


def _write_outputs(model: dict, grid_path: Path, out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    coords = model["coords"]
    triangles = model["triangles"]
    regions = model["regions"]
    interfaces = region_interfaces(triangles, regions)
    contacts_out = []
    for index, contact in enumerate(model["contacts"]):
        adjacent = sorted(contact["adjacent_regions"])
        contacts_out.append({"id": index, "name": contact["name"], "region_id": adjacent[0] if adjacent else 0,
                             "node_ids": contact["node_ids"], "edge_node_ids": contact["edge_node_ids"],
                             **({'adjacent_regions':adjacent} if len(adjacent)>1 else {})})
    mesh = {
        "nodes": [{"id": node_id, "x": xy[0], "y": xy[1]} for node_id, xy in sorted(coords.items())],
        "triangles": triangles,
        "regions": [{"id": r["id"], "name": r["name"], "material": r["material"], "cell_ids": r["cell_ids"]}
                    for r in regions],
        "contacts": contacts_out,
    }
    if "field_geometry" in model:
        mesh["field_geometry"] = model["field_geometry"]
    if model.get("coordinate_literals") is not None:
        for node in mesh["nodes"]:
            node["coordinate_literals"] = model["coordinate_literals"][node["id"]]
    if model.get("interfaces"):
        # Boundary provenance is not a material or a cell-bearing solver region.
        mesh["interfaces"] = [{"name": item["name"], "node_ids": item["node_ids"],
            "edge_node_ids": item["edge_node_ids"],
            "adjacent_regions": sorted(regions[i]["name"] for i in item["adjacent_regions"])}
            for item in model["interfaces"]]
    (out_dir / "mesh.json").write_text(json.dumps(mesh, indent=1) + "\n", encoding="utf-8")
    with (out_dir / "doping.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=DOPING_COLUMNS)
        writer.writeheader()
        number_text = str if model.get("decimal_doping") else lambda value: repr(float(value))
        for row in model["doping"]:
            writer.writerow({"node_id": row["node_id"], "donors_cm3": number_text(row["donors_cm3"]),
                             "acceptors_cm3": number_text(row["acceptors_cm3"])})

    xs = [xy[0] for xy in coords.values()]
    ys = [xy[1] for xy in coords.values()]
    max_deg, min_deg, obtuse = 0.0, 180.0, 0
    for tri in triangles:
        points = [coords[n] for n in tri["node_ids"]]
        angles = _angles_deg(*points)
        max_deg = max(max_deg, max(angles))
        min_deg = min(min_deg, min(angles))
        if _has_obtuse_angle(points):
            obtuse += 1
    extent = (max(xs) - min(xs), max(ys) - min(ys))
    plausible = all(PLAUSIBLE_EXTENT_UM[0] <= e <= PLAUSIBLE_EXTENT_UM[1] for e in extent)
    materials: List[str] = []
    for region in regions:
        if region["material"] not in materials:
            materials.append(region["material"])
    by_kind = {"triangle": int(model["by_kind"].get("triangle", len(triangles)))}
    for key in ("point", "line", "quadrilateral", "tetrahedron", "other"):
        if model["by_kind"].get(key):
            by_kind[key] = int(model["by_kind"][key])
    report = {
        "schema": SCHEMA_ID,
        "source": {"grid_file": grid_path.name, "format": model["format"], "sha256": _sha256(grid_path),
                   "importer": "vela_sdevice.mesh_import dfise_reader v1" if model["format"] == "dfise"
                   else "sentaurus_import --export-dir"},
        "dimension": 2,
        "coordinate_unit": {"declared": model["unit_declared"], "applied_scale_to_um": model["unit_scale"]},
        "bounding_box_um": {"min": [min(xs), min(ys)], "max": [max(xs), max(ys)]},
        "nodes": {"count": len(coords)},
        "elements": {"count": len(triangles), "by_kind": by_kind, "converted_quadrilaterals": 0},
        "regions": [{"name": r["name"], "material": r["material"], "element_count": len(r["cell_ids"]),
                     **({"source_material": r["source_material"]} if r["source_material"] != r["material"] else {})}
                    for r in regions],
        "materials": materials,
        "contacts": [{"name": c["name"], "node_count": len(c["node_ids"]), "edge_count": len(c["edge_node_ids"]),
                      "adjacent_materials": sorted({regions[r]["material"] for r in c["adjacent_regions"]})}
                     for c in model["contacts"]],
        "angles": {"max_deg": max_deg, "obtuse_element_count": obtuse,
                   "obtuse_fraction": (obtuse / len(triangles)) if triangles else 0.0, "min_deg": min_deg},
        "doping": {"file": "doping.csv", "columns": DOPING_COLUMNS, "source_fields": model["source_fields"],
                   "net_only": bool(model["net_only"])},
        "region_interfaces": interfaces,
        "outputs": {"mesh_json": "mesh.json", "doping_csv": "doping.csv"},
        "qualification": {
            "two_dimensional": True,
            "triangles_only": not any(model["by_kind"].get(k) for k in ("quadrilateral", "tetrahedron", "other")),
            "coordinates_plausible": plausible,
            "non_obtuse": obtuse == 0,
            "recommended_node_volume_policy": "barycentric",
            "allow_obtuse": True,
        },
    }
    if model.get("companion") is not None:
        report["source"]["companion_file"] = Path(model["companion"]).name
        report["source"]["companion_sha256"] = _sha256(Path(model["companion"]))
    if model.get("decimal_doping"):
        report["doping"]["number_encoding"] = "decimal"
    if "doping_resolution" in model:
        report["doping"]["resolution"] = model["doping_resolution"]
    if model.get("coordinate_literals") is not None:
        report["coordinate_unit"]["number_encoding"] = "decimal"
    (out_dir / "mesh_qualification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def import_grid(grid_path: os.PathLike, out_dir: os.PathLike, *, importer: Optional[str] = None,
                decimal_doping: bool = False, decimal_coordinates: bool = False,
                doping_policy: Optional[DopingPolicy] = None, ideal_metal: Optional[dict] = None,
                finite_metal: Optional[dict] = None, capture_geometry: bool = False) -> dict:
    """Convert a Sentaurus grid into mesh.json / doping.csv / mesh_qualification.json in ``out_dir``."""
    grid_path = Path(grid_path)
    out_dir = Path(out_dir)
    suffix = grid_path.suffix.lower()
    if not grid_path.is_file():
        raise MeshImportError("E302", f"Grid file '{grid_path.name}' not found")
    if suffix == ".grd":
        model = _load_dfise(grid_path, decimal_doping=decimal_doping,
                            decimal_coordinates=decimal_coordinates, doping_policy=doping_policy)
    elif suffix == ".tdr":
        model = _load_tdr(grid_path, importer, out_dir, doping_policy=doping_policy,
                          decimal_doping=decimal_doping, decimal_coordinates=decimal_coordinates,
                          capture_geometry=capture_geometry)
    else:
        raise MeshImportError("E114", f"Grid file '{grid_path.name}' has an unsupported extension (expected .tdr or .grd)")
    if not model["triangles"]:
        raise MeshImportError("E402", "grid contains no triangles")
    if doping_policy is not None and doping_policy.mode == "reported":
        model["doping_resolution"] = {"mode": "reported", "compute_net": False, "registry": [], "regions": {}}
    if ideal_metal is not None and finite_metal is not None:
        raise MeshImportError("E402", "select one metal model")
    reduction = None
    if ideal_metal is not None:
        from .ideal_metal import project
        try:
            model, reduction = project(model, ideal_metal, SEMICONDUCTOR_MATERIALS)
        except (KeyError, TypeError, ValueError) as error:
            raise MeshImportError("E402", f"invalid equipotential metal reduction: {error}") from error
    native = None
    if finite_metal is not None:
        from .finite_metal import qualify
        try:
            native = qualify(model, finite_metal, SEMICONDUCTOR_MATERIALS)
        except (ValueError, KeyError, TypeError, ArithmeticError) as error:
            raise MeshImportError("E402", f"invalid finite metal inputs: {error}") from error
    report = _write_outputs(model, grid_path, out_dir)
    if reduction is not None:
        (out_dir / "ideal_metal.json").write_text(json.dumps(reduction, indent=2) + "\n", encoding="utf-8")
    if native is not None:
        native["grid_sha256"] = report["source"]["sha256"]
        (out_dir / "finite_metal.json").write_text(json.dumps(native, indent=2) + "\n", encoding="utf-8")
    return report


def check_electrodes(report: dict, electrode_names: Sequence[str]) -> List[dict]:
    """Gate-5 helper: match cmd electrode names against mesh contacts (case-sensitive, like sdevice)."""
    contacts = {c["name"] for c in report.get("contacts", [])}
    result = [{"electrode": name, "matched": name in contacts} for name in electrode_names]
    report.setdefault("qualification", {})["electrodes_checked"] = result
    return result


def _main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(prog="vela_sdevice.mesh_import",
                                     description="Convert a Sentaurus .grd/.dat or .tdr grid into the Vela mesh bundle.")
    parser.add_argument("grid", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--importer", help="sentaurus_import executable for .tdr input")
    args = parser.parse_args(argv)
    try:
        report = import_grid(args.grid, args.out_dir, importer=args.importer)
    except MeshImportError as error:
        print(f"{error.message_id} {error.message}", file=sys.stderr)
        return {"E114": 1, "E302": 3, "E304": 3, "E402": 4}.get(error.message_id, 4)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_main())
