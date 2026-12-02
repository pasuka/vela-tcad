"""Check the SDS reader and the topology used by its geometry toolbars."""
from base64 import b64encode
import json
from pathlib import Path
from struct import pack
import sys
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from vela_workbench_results import read_field, read_region_labels, triangle_edges, visible_edges


def vtu_sample(encoding):
    root = ET.Element("VTKFile", type="UnstructuredGrid", byte_order="LittleEndian", header_type="UInt32")
    grid = ET.SubElement(root, "UnstructuredGrid")
    metadata = ET.SubElement(grid, "FieldData")
    unit = ET.SubElement(metadata, "DataArray", type="String", Name="Unit:ElectricField", format="ascii")
    unit.text = "86 47 99 109 0"
    piece = ET.SubElement(grid, "Piece", NumberOfPoints="4", NumberOfCells="2")

    def add_array(parent, name, values, dtype="Int32", components=1):
        item = ET.SubElement(parent, "DataArray", type=dtype, Name=name, format=encoding,
                             NumberOfComponents=str(components))
        if encoding == "ascii":
            item.text = " ".join(str(value) for value in values)
        else:
            code = {"Int32": "i", "Float64": "d"}[dtype]
            data = pack(f"<{len(values)}{code}", *values)
            item.text = b64encode(pack("<I", len(data)) + data).decode("ascii")

    add_array(metadata, "Stage", (2,), "Float64")
    add_array(ET.SubElement(piece, "Points"), "Points", (0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0), "Float64", 3)
    cells = ET.SubElement(piece, "Cells")
    add_array(cells, "connectivity", (0, 1, 2, 0, 2, 3))
    add_array(cells, "offsets", (3, 6))
    add_array(cells, "types", (5, 5))
    fields = ET.SubElement(piece, "PointData")
    add_array(fields, "ElectricField", (3, 4, 0, 0, 0, 0, 0, 0, 2, 0, 6, 8), "Float64", 3)
    add_array(ET.SubElement(piece, "CellData"), "region_id", (2, 7))
    return root


class WorkbenchResultsTests(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name) / "sample.vtu"

    def read(self, root):
        ET.ElementTree(root).write(self.path, encoding="utf-8")
        return read_field(self.path)

    def test_ascii_and_binary_results_match(self):
        ascii_field = self.read(vtu_sample("ascii"))
        binary_field = self.read(vtu_sample("binary"))
        np.testing.assert_array_equal(ascii_field.points, binary_field.points)
        np.testing.assert_array_equal(ascii_field.triangles, binary_field.triangles)
        np.testing.assert_array_equal(ascii_field.region_ids, binary_field.region_ids)
        np.testing.assert_array_equal(binary_field.region_ids, [2, 7])
        for field in (ascii_field, binary_field):
            np.testing.assert_array_equal(field.quantities["ElectricField"], [5, 0, 2, 10])
            self.assertEqual(field.metadata, {"Stage": 2, "Unit:ElectricField": "V/cm"})

    def test_legacy_result_without_region_ids_keeps_its_outside_edges(self):
        root = vtu_sample("ascii")
        piece = root.find("./UnstructuredGrid/Piece")
        piece.remove(piece.find("CellData"))
        field = self.read(root)
        self.assertIsNone(field.region_ids)
        edges, _, boundaries = triangle_edges(field.triangles, field.region_ids)
        self.assertEqual({tuple(edge) for edge in edges[boundaries]}, {(0, 1), (0, 3), (1, 2), (2, 3)})

    def test_boundaries_follow_regions_and_visibility(self):
        field = self.read(vtu_sample("binary"))
        edges, cell_edges, boundaries = triangle_edges(field.triangles, field.region_ids)
        self.assertEqual(len(edges), 5)
        self.assertTrue(boundaries.all())
        visible = visible_edges(cell_edges, field.region_ids == 7, len(edges))
        self.assertEqual({tuple(edge) for edge in edges[visible & boundaries]}, {(0, 2), (0, 3), (2, 3)})
        self.assertFalse(visible_edges(cell_edges, field.region_ids == 0, len(edges)).any())
        _, _, same_region = triangle_edges(field.triangles, np.array([2, 2]))
        self.assertEqual({tuple(edge) for edge in edges[~same_region]}, {(0, 2)})

    def test_region_labels_are_optional(self):
        mesh = self.path.with_name("mesh.json")
        self.assertEqual(read_region_labels(mesh), {})
        mesh.write_text(json.dumps({"regions": [{"id": 7, "name": "Gate", "material": "Oxide"}]}),
                        encoding="utf-8")
        self.assertEqual(read_region_labels(mesh), {7: ("Gate", "Oxide")})

    def test_invalid_offsets_region_count_and_binary_payload(self):
        cases = (
            ("ascii", ".//Cells/DataArray[@Name='offsets']", "3 5", "triangle offsets"),
            ("ascii", ".//CellData/DataArray", "2", "cell data length"),
            ("binary", ".//PointData/DataArray", "CAAA", "binary VTU array length"),
        )
        for encoding, xpath, damaged, message in cases:
            with self.subTest(xpath=xpath):
                root = vtu_sample(encoding)
                root.find(xpath).text = damaged
                with self.assertRaisesRegex(ValueError, message):
                    self.read(root)

    def test_unsupported_encoding_reports_array_name(self):
        root = vtu_sample("binary")
        root.find(".//Points/DataArray").set("format", "appended")
        with self.assertRaisesRegex(ValueError, "Unsupported VTU encoding appended: Points"):
            self.read(root)


if __name__ == "__main__":
    unittest.main()
