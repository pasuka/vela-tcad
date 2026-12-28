"""Spatial CurrentPlot measurements on the runner's nodal triangle fields."""
from __future__ import annotations

from collections import defaultdict
import math
import xml.etree.ElementTree as ET

from .mesh_import import SEMICONDUCTOR_MATERIALS, map_material
from .vtu import read_numeric_array, regional_scalars


def requests(ir):
    return [entry for entry in ir.get("current_plot", {}).get("entries", []) if "request" in entry]


def matching_regions(regions, request):
    scope = request.get("scope", "all")
    target = request.get("target")
    return [r for r in regions if (
        scope == "all" or
        scope == "semiconductor" and r["material"] in SEMICONDUCTOR_MATERIALS or
        scope == "region" and r["name"] == target or
        scope == "material" and r["material"] == map_material(target))]


def _cross(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


class Measurements:
    """Build reusable interpolation and integration weights in mesh units (µm)."""

    def __init__(self, mesh, entries):
        self.points = [(n["x"], n["y"]) for n in mesh["nodes"]]
        self.mesh = mesh
        self.region_weights = {}
        self.entries = entries
        self.weights = []
        domains = {}
        for entry in entries:
            req = entry["request"]
            if req["operation"] == "sample":
                weights = self._locate(mesh, req["point_um"])
            else:
                key = (req["scope"], req.get("target"))
                if key not in domains:
                    domains[key] = self._domain(mesh, req)
                weights = domains[key]
            self.weights.append(weights)

    def _locate(self, mesh, point, cells=None):
        for cell in mesh["triangles"] if cells is None else cells:
            nodes = cell["node_ids"]
            a, b, c = (self.points[i] for i in nodes)
            det = _cross(a, b, c)
            if not det:
                raise ValueError("CurrentPlot requires nondegenerate triangles")
            bary = (_cross(point, b, c) / det, _cross(a, point, c) / det, _cross(a, b, point) / det)
            if min(bary) >= -1e-12:
                weights = {i: w for i, w in zip(nodes, bary) if w > 0}
                total = math.fsum(weights.values())
                return {i: w / total for i, w in weights.items()}
        return {}

    def _domain(self, mesh, req, regions=None):
        weights = defaultdict(float)
        for region in matching_regions(mesh["regions"], req) if regions is None else regions:
            for index in region["cell_ids"]:
                nodes = mesh["triangles"][index]["node_ids"]
                area = abs(_cross(*(self.points[i] for i in nodes))) / 2
                if not area or not math.isfinite(area):
                    raise ValueError("Invalid CurrentPlot triangle area")
                for i in nodes:
                    weights[i] += area / 3
        if not weights:
            raise ValueError(f"Empty CurrentPlot domain: {req}")
        return dict(sorted(weights.items()))

    def measure(self, req, weights, data, components, unit):
        if not weights:
            return {"status": "outside_mesh"}
        op = req["operation"]
        vector = req["component"] == "vector"
        if components not in (1, 3) or (vector and components != 3):
            return {"status": "component_unavailable"}
        regional = isinstance(data, dict)
        if not regional and len(data) != components * len(self.points):
            raise ValueError("CurrentPlot field length differs from mesh")
        if not all(math.isfinite(data[i if regional else components*i+k])
                   for i in weights for k in range(components)):
            return {"status": "nonfinite_field"}
        if vector:
            value = [math.fsum(w * data[3*i+k] for i, w in weights.items()) for k in range(3)]
            return {"status": "ok", "value": value, "unit": unit}

        def scalar(i):
            return data[i] if components == 1 else math.hypot(*data[3*i:3*i+3])

        result = {"status": "ok", "unit": unit}
        if op in ("maximum", "minimum"):
            node = (max if op == "maximum" else min)(weights, key=scalar)
            result["value"] = scalar(node)
            if req.get("coordinates"):
                if regional:
                    node, result["region_id"] = node
                result["point_um"] = self.points[node]
                result["node_id"] = node
        else:
            value = math.fsum(w * scalar(i) for i, w in weights.items())
            if op == "average":
                value /= math.fsum(weights.values())
            elif op == "integrate":
                # An area in µm² times 1 µm depth is 1e-12 cm³ per µm².
                if unit in ("cm^-3*s^-1", "cm^-3 s^-1", "cm^-3"):
                    value *= 1e-12
                    result["unit"] = "1/um" if unit == "cm^-3" else "1/(s*um)"
                else:
                    result["unit"] = f"({unit})*um^2"
            result["value"] = value
        return result

    def _regional(self, req, regions, unit):
        if req["component"] == "vector":
            return {"status": "component_unavailable"}
        sample = req["operation"] == "sample"
        key = (req.get("scope"), req.get("target"), tuple(req.get("point_um", ())))
        if key not in self.region_weights:
            sides = {}
            for region in matching_regions(self.mesh["regions"], req):
                if sample:
                    cells = (self.mesh["triangles"][i] for i in region["cell_ids"])
                    weights = self._locate(self.mesh, req["point_um"], cells)
                else:
                    weights = self._domain(self.mesh, req, [region])
                if weights:
                    sides[region["id"]] = weights
            self.region_weights[key] = sides
        sides = self.region_weights[key]
        if not sides:
            return {"status": "outside_mesh"}
        if not sides.keys() <= regions.keys():
            return {"status": "field_unavailable"}
        if sample:
            values = [math.fsum(w * regions[r][i] for i, w in weights.items()) for r, weights in sides.items()]
            if not all(math.isfinite(v) for v in values):
                return {"status": "nonfinite_field"}
            if any(not math.isclose(v, values[0], rel_tol=1e-14) for v in values):
                return {"status": "ambiguous_interface"}
            return {"status": "ok", "unit": unit, "value": values[0]}
        weights = {(i, r): w for r, local in sides.items() for i, w in local.items()}
        data = {key: regions[key[1]][key[0]] for key in weights}
        return self.measure(req, dict(sorted(weights.items())), data, 1, unit)

    def frame(self, path):
        try:
            doc = ET.parse(path).getroot()
            piece, = doc.findall("./UnstructuredGrid/Piece")
            coords = read_numeric_array(piece.find("Points/DataArray"), doc)
            if len(coords) != 3 * len(self.points) or any(
                    not math.isclose(coords[3*i+k], x, rel_tol=1e-13, abs_tol=1e-13)
                    for i, point in enumerate(self.points) for k, x in enumerate(point)):
                raise ValueError("CurrentPlot requires the original ordered mesh vertices")
            units = {a.get("Name")[5:]: bytes(map(int, a.text.split())).rstrip(b"\0").decode("ascii")
                     for a in doc.findall(".//FieldData/DataArray")
                     if a.get("Name", "").startswith("Unit:") and a.get("type") == "String"}
            arrays = {}
            for a in piece.findall("./PointData/DataArray"):
                name = a.get("Name")
                if name in arrays:
                    raise ValueError(f"Duplicate nodal field {name}")
                arrays[name] = a
            regional = regional_scalars(doc, self.mesh, units)
            values = {}
            results = []
            for entry, weights in zip(self.entries, self.weights, strict=True):
                req = entry["request"]
                name = req["data_name"]
                if name in regional:
                    unit, regions = regional[name]
                    results.append(self._regional(req, regions, unit))
                    continue
                if name not in arrays or not units.get(name):
                    results.append({"status": "field_unavailable"})
                    continue
                if name not in values:
                    values[name] = read_numeric_array(arrays[name], doc)
                results.append(self.measure(req, weights, values[name],
                                            int(arrays[name].get("NumberOfComponents", "1")), units[name]))
            return results
        except (ET.ParseError, AttributeError, TypeError, OverflowError) as exc:
            raise ValueError(f"Invalid CurrentPlot frame {path.name}: {exc}") from exc
