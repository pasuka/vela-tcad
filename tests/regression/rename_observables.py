"""Numerical evidence shared by the original/renamed sd-sim fixture pairs."""

import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET

from vela_sdevice.vtu import read_numeric_array


def run_fixture(command, root):
    """Keep successful CTest output short enough to retain the numerical summary."""
    result = subprocess.run(command, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        print(result.stdout.decode(errors="replace"), file=sys.stderr)
        result.check_returncode()


def accepted_points(path, terminals, extra=()):
    """Read in logical terminal order, retaining the exact printed precision."""
    columns = ["bias_V", "iterations", *extra]
    for name in terminals:
        columns.extend(f"contact_{name}_{carrier}_A_per_um" for carrier in ("electron", "hole", "total"))
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or any(reader.fieldnames.count(c) != 1 for c in columns):
            raise ValueError(f"Missing or ambiguous terminal data in {path}: {reader.fieldnames}")
        points = [tuple(Decimal(row[k]) for k in columns) for row in reader if row["converged"] == "1"]
    if not points or not all(v.is_finite() for row in points for v in row):
        raise ValueError(f"Missing or non-finite accepted points in {path}")
    return points


def nodal_fields(path, *, expected_nodes=None):
    grid = ET.parse(path).getroot()
    fields = {}
    piece, = grid.findall(".//Piece")
    count = int(piece.attrib["NumberOfPoints"])
    if expected_nodes is not None and count != expected_nodes:
        raise ValueError(f"Unexpected node count {count}")
    for array in piece.findall("./PointData/DataArray"):
        name = array.get("Name")
        values = read_numeric_array(array, grid)
        components = int(array.get("NumberOfComponents", "1"))
        if (not name or name in fields or count <= 0 or len(values) != count * components
                or not all(map(math.isfinite, values))):
            raise ValueError(f"Invalid or duplicate nodal array {name}")
        fields[name] = (array.get("type"), components, hashlib.sha256(values.tobytes()).hexdigest())
    if not fields:
        raise ValueError("No final nodal arrays")
    return fields


def report_match(case, curves, fields, *, extra=(), **details):
    # KCL is a diagnostic for the matched traces, not an extra physical tolerance.
    with localcontext() as ctx:
        ctx.prec = 64
        peak = max(abs(sum(row[4 + len(extra)::3])) for stage in curves for row in stage)
    print("RENAME_RESULT=" + json.dumps(dict(
        case=case, points=list(map(len, curves)), fields=len(fields),
        max_abs_sum_A_per_um=str(peak), **details)), flush=True)
