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
from vela_workbench_archive import match_builtin, read_archive, read_snapshots, stage_result_catalog
from vela_workbench_cases import Case
from vela_workbench_results import (
    read_field, read_region_labels, tdr_inventory_field, terminal_points, triangle_edges, visible_edges,
)
from vela_workbench_settings import Settings, default_results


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

    def test_archive_rebases_node_results_in_a_group_or_archive(self):
        root = self.path.parent
        project = root / "projects" / "mos"
        node = project / "results" / "n7-model"
        run = node / "run1"
        run.mkdir(parents=True)
        previous = "/vm/old/projects/mos/results/n7-model"
        (project / "gtree.dat").touch()
        (project / "n7_sd_sim_results.txt").write_text(previous)
        (node / "comparison.json").write_text(json.dumps({
            "group": "mos", "node": 7, "case": "model",
            "attempts": [{"directory": f"{previous}/run1", "argv": ["model.cmd"],
                          "check_only": False, "final_vtu": "out.vtu", "curves": {"id.plt": {}},
                          "tdr": {"path": f"{previous}/run1/out.tdr"}},
                         {"directory": f"{previous}/run2", "argv": ["check.cmd"], "check_only": True}],
        }))
        (run / "out.pvd").write_text(
            '<VTKFile><Collection><DataSet timestep="2" file="snapshot.vtu"/></Collection></VTKFile>')
        attempts = read_archive(root)
        self.assertEqual(attempts, read_archive(project))
        self.assertEqual(attempts[0].script, run.resolve() / "model.cmd")
        self.assertEqual(attempts[0].tdr, run.resolve() / "out.tdr")
        self.assertEqual(read_snapshots(attempts[0].pvd), (("2", run.resolve() / "snapshot.vtu"),))
        self.assertTrue(attempts[1].check_only)
        self.assertIsNone(attempts[1].final_vtu)
        for name in ("model.cmd", "out.vtu", "out.tdr", "id.plt", "snapshot.vtu", "unused.csv"):
            (run / name).write_text(name)
        builtin = root / "builtin"
        builtin.mkdir()
        (builtin / "model.cmd").write_bytes(b"model.cmd\r\n")
        (run / "model.cmd").write_bytes(b"model.cmd\n")
        cases = {"model": Case("Model", builtin, ["--plot-final-only", "model.cmd"],
                               {"model.cmd": ""}, "work", "run.log")}
        self.assertEqual(match_builtin(attempts[0], cases), "model")
        (builtin / "model.cmd").write_text("different input")
        self.assertIsNone(match_builtin(attempts[0], cases))
        (builtin / "model.cmd").write_bytes(b"model.cmd\r\n")
        (node / "run2").mkdir()
        (node / "run2" / "check.cmd").write_text("check")
        staged = root / "delivery"
        self.assertEqual(stage_result_catalog(root, staged, cases), 2)
        relocated = root / "relocated"
        staged.rename(relocated)
        bundled = read_archive(relocated)
        self.assertEqual(bundled[0].tdr.read_text(), "out.tdr")
        self.assertEqual(bundled[0].builtin_case, "model")
        self.assertEqual(read_snapshots(bundled[0].pvd)[0][1].read_text(), "snapshot.vtu")
        self.assertFalse(any(relocated.rglob("unused.csv")))
        (project / "n7_sd_sim_results.txt").write_text("/vm/old/projects/mos/results/../outside")
        with self.assertRaisesRegex(ValueError, "leaves its directory"):
            read_archive(project)

    def test_tdr_fields_preserve_different_values_on_shared_regional_nodes(self):
        field = tdr_inventory_field({
            "coordinate_unit": "um",
            "geometry": {"vertices": [[0, 0], [1, 0], [0, 1], [1, 1]], "regions": [
                {"index": 1, "name": "Si", "material": "Silicon", "triangles": [[0, 1, 2]]},
                {"index": 3, "name": "Ox", "material": "Oxide", "triangles": [[1, 3, 2]]},
            ]},
            "fields": [
                {"region": 1, "name": "Potential", "unit": "V", "components": 1, "raw_values": [0, 1, 2]},
                {"region": 3, "name": "Potential", "unit": "V", "components": 1, "raw_values": [3, 4, 5]},
                {"region": 1, "name": "Mobility", "unit": "cm^2/V/s", "components": 1, "raw_values": [1, 1, 1]},
            ],
        })
        np.testing.assert_array_equal(field.region_ids, [1, 3])
        np.testing.assert_array_equal(field.plot_node_ids[field.plot_triangles], field.triangles)
        np.testing.assert_array_equal(field.quantities["Potential"][field.plot_triangles],
                                      [[0, 1, 2], [3, 5, 4]])
        self.assertTrue(np.isnan(field.quantities["Mobility"])[field.plot_triangles[1]].all())

    def test_curve_points_use_the_selected_terminal(self):
        row = {"gate": {"outer_voltage_V": 1.5, "inner_voltage_V": 1.25, "total_current_A_per_um": 2e-6}}
        self.assertEqual(terminal_points([row], "gate", "inner"), [(1.25, 2e-6)])
        self.assertEqual(terminal_points([row], "gate", "outer"), [(1.5, 2e-6)])

    def test_default_result_path_is_relative_to_the_config_that_set_it(self):
        bundled = self.path.with_name("sds-defaults.json")
        bundled.write_text('{"default_results_path": "results"}')
        user = bundled.parent / "user" / "settings.json"
        self.assertEqual(default_results(Settings(), user, bundled), bundled.parent.resolve() / "results")
        self.assertEqual(default_results(Settings(default_results_path="others"), user, bundled),
                         user.parent.resolve() / "others")
        self.assertIsNone(default_results(Settings(default_results_path=""), user, bundled))


if __name__ == "__main__":
    unittest.main()
