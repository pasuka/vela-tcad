"""Read complete, published solver records and VTU metadata."""
from __future__ import annotations

import csv
import io
from pathlib import Path
import re
import xml.etree.ElementTree as ET


def _vtu_arrays(path):
    arrays = set()
    with Path(path).open("rb") as stream:
        domain = None
        for event, item in ET.iterparse(stream, events=("start", "end")):
            if event == "start" and item.tag == "AppendedData" and item.get("encoding") == "raw":
                # All array descriptors precede the opaque bytes, which are not XML.
                # Check the closing tags without streaming the payload through Expat.
                size = stream.seek(0, io.SEEK_END)
                stream.seek(max(0, size - io.DEFAULT_BUFFER_SIZE))
                if not re.search(rb"</AppendedData>\s*</VTKFile>\s*\Z", stream.read()):
                    raise ET.ParseError("incomplete raw AppendedData")
                break
            if item.tag in ("PointData", "CellData", "FieldData"):
                domain = item.tag if event == "start" else None
            elif event == "start" and item.tag == "DataArray" and domain:
                name = item.get("Name", "")
                if domain == "FieldData":
                    if name.startswith("RegionPoint:"):
                        arrays.add(("RegionPoint", name.split(":", 2)[-1], item.get("NumberOfComponents", "1")))
                else:
                    arrays.add((domain, name, item.get("NumberOfComponents", "1")))
            if event == "end":
                item.clear()
    return arrays


def resolve_plot_fields(path, requests):
    """Match explicit Plot requests against the arrays in the final published VTU."""
    if not requests:
        return []
    try:
        arrays = _vtu_arrays(path) if path is not None else set()
    except ET.ParseError as exc:
        raise OSError(f"Invalid final VTU in {path}: {exc}") from exc
    result = []
    for field in requests:
        name, component = field["data_name"], field["component"]
        expected = ("CellData" if component == "element" else "PointData",
                    name, "3" if component == "vector" else "1")
        status = ("unknown" if not name else "no_snapshot" if path is None else
                  "written" if expected in arrays else "unavailable")
        if component == "scalar" and ("RegionPoint", name, "1") in arrays:
            result.append({**field, "status": "written", "association": "region_point"})
        else:
            result.append({**field, "status": status})
    return result


def accepted_records(path):
    return [record for _, record in indexed_accepted_records(path)]


def indexed_accepted_records(path):
    """Keep original CSV row indices for joining VTU PointIndex after rejected steps."""
    try:
        text = Path(path).read_text(encoding="utf-8-sig")
    except FileNotFoundError:
        return []
    # A runner may be halfway through a row. Never publish that row.
    if not text.endswith("\n"):
        text = text[:text.rfind("\n") + 1]
    return [(i, r) for i, r in enumerate(csv.DictReader(io.StringIO(text))) if None not in r and
            all(v is not None for v in r.values()) and r.get("converged", "1") in ("1", "true")]


def vtu_metadata(path):
    data = Path(path).read_bytes()
    marker = data.find(b"<AppendedData")
    prefix = data if marker < 0 else data[:marker]
    if not data.rstrip().endswith(b"</VTKFile>"):
        return None
    text = prefix.decode("utf-8")
    result = {}
    for dtype, name, value in re.findall(r'<DataArray type="([^"]+)" Name="([^"]+)"[^>]*>\s*([^<]*)</DataArray>', text):
        if dtype == "String":
            result[name] = bytes(int(v) for v in value.split() if int(v)).decode("utf-8")
        elif value.strip():
            try:
                result[name] = float(value.strip())
            except ValueError:
                pass  # ordinary mesh arrays contain multiple values
    return result
