"""Decode the numeric ASCII and inline binary arrays emitted by Vela."""
from array import array
import base64
import sys


_TYPES = {
    "Float32": "f",
    "Float64": "d",
    "Int32": "i",
    "Int64": "q",
    "UInt8": "B",
    "UInt32": "I",
}


def read_numeric_array(element, vtk_file=None):
    if element is None:
        raise ValueError("Missing VTU array")
    name = element.get("Name", "Points")
    dtype = element.get("type", "Float64")
    if dtype not in _TYPES:
        raise ValueError(f"Unsupported VTU array type {dtype}: {name}")

    values = array(_TYPES[dtype])
    encoding = element.get("format", "ascii")
    text = element.text or ""
    if encoding == "ascii":
        parse = float if dtype.startswith("Float") else int
        values.extend(parse(token) for token in text.split())
    elif encoding == "binary":
        attributes = vtk_file.attrib if vtk_file is not None else {}
        if (attributes.get("byte_order", "LittleEndian") != "LittleEndian"
                or attributes.get("header_type", "UInt32") != "UInt32"
                or "compressor" in attributes):
            raise ValueError("Expected uncompressed little-endian VTU with UInt32 headers")
        raw = base64.b64decode("".join(text.split()), validate=True)
        size = len(raw) - 4
        if size < 0 or int.from_bytes(raw[:4], "little") != size or size % values.itemsize:
            raise ValueError(f"Invalid inline binary VTU array length: {name}")
        values.frombytes(memoryview(raw)[4:])
        if sys.byteorder != "little":
            values.byteswap()
    else:
        raise ValueError(f"Unsupported VTU encoding {encoding}: {name}")

    components = int(element.get("NumberOfComponents", "1"))
    if components < 1 or len(values) % components:
        raise ValueError(f"Invalid VTU array shape: {name}")
    return values


def regional_scalars(document, mesh, units):
    """Read per-region scalars in ascending global vertex order, without merging interface sides."""
    result = {}
    nodes = {}
    for field in document.findall("./UnstructuredGrid/FieldData/DataArray"):
        key = field.get("Name", "")
        if not key.startswith("RegionPoint:"):
            continue
        _, tag, name = key.split(":", 2)
        region_id = int(tag)
        unit = units.get(key)
        if not name or not unit or field.get("NumberOfComponents", "1") != "1":
            raise ValueError(f"Invalid regional scalar {key}")
        if region_id not in nodes:
            region, = [r for r in mesh["regions"] if r["id"] == region_id]
            nodes[region_id] = sorted({i for c in region["cell_ids"] for i in mesh["triangles"][c]["node_ids"]})
        ids = nodes[region_id]
        values = read_numeric_array(field, document)
        if not ids or len(values) != len(ids) or int(field.get("NumberOfTuples", "-1")) != len(ids):
            raise ValueError(f"Invalid regional vertex count for {key}")
        previous_unit, regions = result.setdefault(name, (unit, {}))
        # A conventional nodal projection may coexist with the regional
        # values for visualization. It must describe the same quantity.
        if units.get(name, unit) != unit or previous_unit != unit or region_id in regions:
            raise ValueError(f"Conflicting regional field {key}")
        regions[region_id] = dict(zip(ids, values, strict=True))
    return result
