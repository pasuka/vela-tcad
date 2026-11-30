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
