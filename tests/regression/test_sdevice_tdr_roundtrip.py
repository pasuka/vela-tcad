"""Exercise sd-sim and two-dimensional, global nodal DF-ISE interchange."""

import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile
import unittest
import xml.etree.ElementTree as ET

from scripts.compare_sentaurus_tdr_tdx import iter_dat_datasets
from scripts.sdevice_regression_outputs import TDR_FORMATS, require_final_tdr
from scripts.sentaurus_mesh_exporters import write_dfise
from scripts.vela_sdevice.mesh_import import import_grid
from scripts.vela_sdevice.orchestrator.tdr import _mesh_geometry, write_final_tdr
from scripts.vela_sdevice.output_metadata import vtu_metadata
from scripts.vela_sdevice.plt import read_plt_document
from scripts.vela_sdevice.vtu import read_numeric_array

REPO = Path(__file__).resolve().parents[2]
ARCHIVE = REPO / "reference_tcad/pn2d_sentaurus2018/ci/pn2d-ci-reference-v1.tar.gz"
GRID = "pn2d_msh.grd"
CMD = "pn2d_0v_sdevice.cmd"
DOPING_FIELDS = ("DopingConcentration", "PhosphorusActiveConcentration", "BoronActiveConcentration")
FIELD_UNITS = {
    "ElectrostaticPotential": ("V", "V", 1, 1e-10),
    "eDensity": ("cm^-3", "cm^-3", 1, 1.0),
    "hDensity": ("cm^-3", "cm^-3", 1, 1.0),
    "ElectricField": ("V/cm", "V*cm^-1", 2, 1e-5),
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def region_nodes(region):
    return sorted({i for triangle in region["triangles"] for i in triangle})


def topology(geometry):
    """Normalize winding without discarding contact or interface ownership."""
    return {
        r["name"]: (r["type"], r.get("material", ""),
                    sorted(tuple(sorted(t)) for t in r["triangles"]),
                    sorted(tuple(sorted(e)) for e in r["edges"]), sorted(r["points"]),
                    sorted(geometry["regions"][i]["name"] for i in r["adjacent_regions"]))
        for r in geometry["regions"]
    }


def write_fixture_dfise(path, geometry, datasets):
    """Adapt the test fixtures to the DF-ISE exporter."""
    bulk = [r for r in geometry["regions"] if r["type"] == 0]
    cells = [dict(node_ids=t, region_id=r["index"], material_id=r["index"])
             for r in bulk for t in r["triangles"]]
    for index, cell in enumerate(cells):
        cell["dfise_id"] = index
    boundaries = [r for r in geometry["regions"] if r["type"] in (1, 2)]
    if any(r["points"] for r in boundaries):
        raise ValueError("The fixture adapter supports edge-based contacts and interfaces")
    bundle = {
        "nodes": [dict(x=x, y=y) for x, y in geometry["vertices"]],
        "triangles": cells,
        "regions": [dict(id=r["index"], name=r["name"]) for r in bulk],
        "materials": [dict(id=r["index"], name=r["material"]) for r in bulk],
        "lines": [dict(node_ids=e, physical_curve_tags=[r["index"]])
                  for r in boundaries for e in r["edges"]],
        **{kind: [dict(name=r["name"], physical_tag=r["index"]) for r in boundaries if r["type"] == code]
           for kind, code in (("contacts", 1), ("interfaces", 2))},
    }
    write_dfise(path, path.with_suffix(".dat"), bundle, nodal_datasets=datasets)


def write_two_material_fixture(path):
    # Silicon and oxide share an explicit interface edge, with a contact on each exterior.
    def region(index, name, kind, *, material="", triangles=(), edges=(), adjacent=()):
        return dict(index=index, name=name, type=kind, material=material, triangles=triangles,
                    edges=edges, points=[], adjacent_regions=adjacent)

    geometry = {
        "vertices": [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]],
        "regions": [
            region(0, "R.Si", 0, material="Silicon", triangles=[[0, 1, 4], [0, 4, 3]]),
            region(1, "R.Ox", 0, material="Oxide", triangles=[[1, 2, 5], [1, 5, 4]]),
            region(2, "Anode", 1, edges=[[0, 3]], adjacent=[0]),
            region(3, "Gate", 1, edges=[[2, 5]], adjacent=[1]),
            region(4, "R.Si/R.Ox", 2, edges=[[1, 4]], adjacent=[0, 1]),
        ],
    }
    donors = [2e16, 1e15, 0, 3e16, 2e15, 0]
    acceptors = [5e15, 3e15, 0, 7e15, 6e15, 0]
    net = [d - a for d, a in zip(donors, acceptors)]
    write_fixture_dfise(path, geometry, dict(zip(DOPING_FIELDS, (net, donors, acceptors))))
    return geometry


class Pn2dFixtures:
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.launcher = os.environ["VELA_SD_SIM"]
        self.source = self.work / "pn2d"
        self.source.mkdir()
        with tarfile.open(ARCHIVE) as archive:
            for name in (GRID, Path(GRID).with_suffix(".dat").name, CMD, "models.par"):
                with archive.extractfile(f"base/0v/{name}") as member:
                    (self.source / name).write_bytes(member.read())

    def run_command(self, executable, arguments, cwd, *, env=None):
        result = subprocess.run([executable, *map(str, arguments)], cwd=cwd, env=env,
                                capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


class TdrFixtures(Pn2dFixtures):
    def setUp(self):
        super().setUp()
        self.importer = os.environ["VELA_SENTAURUS_IMPORT"]

    def import_dfise(self, grid, work):
        qualification = import_grid(grid, work)
        _, geometry = _mesh_geometry(work, qualification)
        self.assertEqual(qualification["coordinate_unit"]["applied_scale_to_um"], 1)
        data = list(iter_dat_datasets(grid.with_suffix(".dat")))
        self.assertCountEqual([name for name, _ in data], DOPING_FIELDS)
        material_names = {r["name"] for r in geometry["regions"] if r["type"] == 0}
        for _, field in data:
            self.assertEqual((field["location"], field["dimension"]), ("vertex", 1))
            self.assertEqual(field["count"], len(geometry["vertices"]))
            self.assertEqual(len(field["values"]), field["count"])
            self.assertEqual(set(field["regions"]), material_names)
        return geometry, {name: field["values"] for name, field in data}

    def make_input_tdr(self, geometry, datasets, path, fmt):
        fields = []
        for region in geometry["regions"]:
            if region["type"] != 0:
                continue
            nodes = region_nodes(region)
            fields.extend(dict(name=name, region=region["index"], unit="cm^-3", components=1,
                               count=len(nodes), values=[values[i] for i in nodes])
                          for name, values in datasets.items())
        snapshot = path.with_suffix(".json")
        snapshot.write_text(json.dumps({**geometry, "fields": fields}, allow_nan=False), encoding="utf-8")
        self.run_command(self.importer, (f"--write-{fmt}-tdr", snapshot.name, path.name), path.parent)
        with path.open("rb") as stream:
            self.assertEqual(stream.read(8), TDR_FORMATS[fmt][1])

    def inventory(self, tdr):
        output = tdr.with_suffix(".inventory.json")
        self.run_command(self.importer, ("--tdr", tdr.name, "--field-values-json", output.name), tdr.parent)
        return read_json(output)

    def assert_geometry(self, expected, actual):
        self.assertEqual(topology(expected), topology(actual))
        self.assertEqual(len(expected["vertices"]), len(actual["vertices"]))
        for reference, candidate in zip(expected["vertices"], actual["vertices"], strict=True):
            for a, b in zip(reference, candidate, strict=True):
                self.assertAlmostEqual(a, b, delta=1e-13)

    def read_input_tdr(self, path, geometry, datasets):
        decoded = self.inventory(path)
        self.assertEqual(decoded["coordinate_unit"], "um")
        self.assert_geometry(geometry, decoded["geometry"])
        reconstructed = {name: {} for name in datasets}
        bulk = {r["index"]: region_nodes(r) for r in decoded["geometry"]["regions"] if r["type"] == 0}
        self.assertCountEqual([(f["name"], f["region"]) for f in decoded["fields"]],
                              [(name, region) for name in datasets for region in bulk])
        for field in decoded["fields"]:
            name = field["name"]
            nodes = bulk[field["region"]]
            self.assertEqual((field["unit"], field["components"], field["values"]),
                             ("cm^-3", 1, len(nodes)))
            self.assertEqual(field["raw_values"], [datasets[name][node] for node in nodes])
            for node, value in zip(nodes, field["raw_values"], strict=True):
                self.assertEqual(reconstructed[name].setdefault(node, value), value)
        return decoded["geometry"], {
            name: [values[i] for i in range(len(geometry["vertices"]))]
            for name, values in reconstructed.items()
        }

    def solve(self, grid, directory, *, output_format=None):
        directory.mkdir()
        shutil.copyfile(grid, directory / grid.name)
        if grid.suffix == ".grd":
            shutil.copyfile(grid.with_suffix(".dat"), directory / grid.with_suffix(".dat").name)
        shutil.copyfile(self.source / "models.par", directory / "models.par")
        deck = (self.source / CMD).read_text(encoding="utf-8")
        deck, count = re.subn(r'(\bGrid\s*=\s*")[^"]+(")', rf"\g<1>{grid.name}\2", deck)
        self.assertEqual(count, 1)
        (directory / CMD).write_text(deck, encoding="utf-8")

        env = dict(os.environ, VELA_LINEAR_SOLVER="sparselu", VELA_LINEAR_THREADS="1")
        args = ["--threads", "1", "--allow-lossy", "--exit-on-failure", "--plot-final-only"]
        if output_format:
            args.append(f"--tdr-format={output_format}")
        self.run_command(self.launcher, (*args, CMD), directory, env=env)
        manifest_path, = directory.glob("*_vela/run_manifest.json")
        manifest = read_json(manifest_path)
        final = manifest["stages"][-1]
        self.assertEqual(manifest["exit_code"], 0)
        self.assertTrue(final["goal_reached"])
        self.assertEqual(final["reached_voltages_V"], {"Anode": 0.0, "Cathode": 0.0})
        self.assertGreater(final["accepted_points"], 0)

        plan = read_json(manifest_path.with_name("stage_plan.json"))
        vtu = directory / plan["outputs"]["final_vtu"]
        metadata = vtu_metadata(vtu)
        self.assertEqual((metadata["Converged"], metadata["Bias_V"], metadata["PointIndex"]),
                         (1, 0, final["accepted_points"] - 1))
        document = ET.parse(vtu).getroot()
        fields = {}
        for name, (vtu_unit, _, count, _) in FIELD_UNITS.items():
            self.assertEqual(metadata[f"Unit:{name}"], vtu_unit)
            array = document.find(f".//PointData/DataArray[@Name='{name}']")
            values = read_numeric_array(array, document)
            stride = int(array.get("NumberOfComponents", "1"))
            self.assertIn(stride, (2, 3) if count == 2 else (1,))
            if stride > count:
                self.assertTrue(all(value == 0 for value in values[count::stride]))
            fields[name] = [v for i, v in enumerate(values) if i % stride < count]
            self.assertTrue(fields[name] and all(math.isfinite(v) for v in fields[name]))

        for name in ("eDensity", "hDensity"):
            self.assertGreater(min(fields[name]), 0)
        self.assertGreater(max(map(abs, fields["ElectricField"])), 0)

        curve, = directory.glob("pn2d_0v*.plt")
        electrodes, rows = read_plt_document(curve.read_text(encoding="ascii"))
        self.assertCountEqual(electrodes, ("Anode", "Cathode"))
        self.assertTrue(rows)
        terminals = {name: rows[-1][name] for name in electrodes}
        for port in terminals.values():
            self.assertEqual((port["inner_voltage_V"], port["outer_voltage_V"]), (0, 0))
        currents = {name: port["total_current_A_per_um"] for name, port in terminals.items()}
        self.assertAlmostEqual(sum(currents.values()), 0, delta=1e-13)

        native = None
        if output_format:
            output = require_final_tdr(manifest, expected_format=output_format)
            tdr = Path(output["path"])
            self.assertEqual(hashlib.sha256(tdr.read_bytes()).hexdigest(), output["sha256"])
            native = self.inventory(tdr)
            self.assertEqual(native["coordinate_unit"], "um")
            for name, (_, unit, count, _) in FIELD_UNITS.items():
                field, = (f for f in native["fields"] if f["name"] == name)
                self.assertEqual((field["unit"], field["components"]), (unit, count))
                self.assertEqual(field["raw_values"], fields[name])
        return fields, currents, native

    def assert_solutions(self, reference, candidate):
        fields, currents, _ = reference
        actual_fields, actual_currents, _ = candidate
        for name, (_, _, _, atol) in FIELD_UNITS.items():
            self.assertEqual(len(fields[name]), len(actual_fields[name]))
            for index, (a, b) in enumerate(zip(fields[name], actual_fields[name], strict=True)):
                self.assertTrue(math.isclose(a, b, rel_tol=1e-8, abs_tol=atol),
                                f"{name}[{index}]: {a} != {b}")
        for name, value in currents.items():
            self.assertAlmostEqual(value, actual_currents[name], delta=1e-13)


class TdrFormatSolves(TdrFixtures, unittest.TestCase):
    def test_isothermal_temperature_in_kelvin(self):
        deck = self.source / CMD
        original = deck.read_text(encoding="utf-8")
        for temperature, keyword in ((300, "Temperature"), (320, "LatticeTemperature")):
            text = original.replace("Physics {", f"Physics {{\n  Temperature={temperature}", 1)
            deck.write_text(text.replace("Plot {", f"Plot {{\n  {keyword}", 1), encoding="utf-8")
            for fmt in TDR_FORMATS:
                with self.subTest(fmt=fmt, temperature=temperature, keyword=keyword):
                    directory = self.work / f"temperature-{temperature}-{fmt}"
                    fields, _, native = self.solve(self.source / GRID, directory, output_format=fmt)
                    work, = directory.glob("*_vela")
                    vtu = directory / read_json(work / "stage_plan.json")["outputs"]["final_vtu"]
                    name = "LatticeTemperature"
                    self.assertEqual(vtu_metadata(vtu)[f"Unit:{name}"], "K")
                    document = ET.parse(vtu).getroot()
                    array = document.find(f".//PointData/DataArray[@Name='{name}']")
                    expected = [temperature] * len(fields["eDensity"])
                    self.assertEqual(list(read_numeric_array(array, document)), expected)
                    field, = (f for f in native["fields"] if f["name"] == name)
                    self.assertEqual((field["unit"], field["components"]), ("K", 1))
                    self.assertEqual(field["raw_values"], expected)

    def test_current_plot_srh_lifetimes_export_in_seconds(self):
        deck = self.source / CMD
        deck.write_text("CurrentPlot { eLifetime(Average(Semiconductor)) "
                        "hLifetime(Minimum(Semiconductor)) }\n" + deck.read_text(encoding="utf-8"),
                        encoding="utf-8")
        for fmt in TDR_FORMATS:
            with self.subTest(fmt=fmt):
                directory = self.work / f"lifetimes-{fmt}"
                _, _, native = self.solve(self.source / GRID, directory, output_format=fmt)
                work, = directory.glob("*_vela")
                report = read_json(work / "current_plot.json")
                self.assertEqual(report["unavailable"], 0)
                results = report["stages"][-1]["samples"][-1]["values"]
                vtu = directory / read_json(work / "stage_plan.json")["outputs"]["final_vtu"]
                document = ET.parse(vtu).getroot()
                for name, result in zip(("eLifetime", "hLifetime"), results, strict=True):
                    field, = (f for f in native["fields"] if f["name"] == name)
                    self.assertEqual((field["unit"], field["components"]), ("s", 1))
                    array = document.find(f".//PointData/DataArray[@Name='{name}']")
                    values = list(read_numeric_array(array, document))
                    self.assertEqual(field["raw_values"], values)
                    self.assertGreater(min(values), 0)
                    self.assertEqual(result["unit"], "s")
                    if name == "hLifetime":
                        self.assertEqual(result["value"], min(values))
                    else:
                        self.assertLessEqual(min(values) * (1 - 1e-12), result["value"])
                        self.assertLessEqual(result["value"], max(values) * (1 + 1e-12))

    def test_regional_lifetimes_are_not_copied_to_oxide(self):
        grid = self.work / "two-material.grd"
        write_two_material_fixture(grid)
        work = self.work / "regional"
        qualification = import_grid(grid, work)
        mesh, geometry = _mesh_geometry(work, qualification)
        silicon, = [r for r in mesh["regions"] if r["name"] == "R.Si"]
        nodes = sorted({i for c in silicon["cell_ids"] for i in mesh["triangles"][c]["node_ids"]})
        expected = [(i + 1) * 1e-9 for i in nodes]
        name = f'RegionPoint:{silicon["id"]}:eLifetime'
        def array(key, values, kind="Int32", attrs=""):
            text = " ".join(map(str, values))
            return f'<DataArray Name="{key}" type="{kind}" {attrs}>{text}</DataArray>'
        cells = mesh["triangles"]
        path = work / "regional.vtu"
        path.write_text('<VTKFile><UnstructuredGrid><FieldData>' +
            array("Unit:" + name, [115, 0], "String") +
            array(name, expected, "Float64", f'NumberOfTuples="{len(nodes)}"') +
            '</FieldData><Piece><Points>' +
            array("Points", [v for x, y in geometry["vertices"] for v in (x, y, 0)], "Float64") +
            '</Points><Cells>' + array("connectivity", [i for c in cells for i in c["node_ids"]]) +
            array("types", [5]*len(cells)) + array("offsets", range(3, len(cells)*3+1, 3)) +
            '</Cells><CellData>' + array("region_id", [c["region_id"] for c in cells]) +
            '</CellData></Piece></UnstructuredGrid></VTKFile>')
        for fmt in TDR_FORMATS:
            with self.subTest(fmt=fmt):
                output = self.work / f"regional-{fmt}.tdr"
                write_final_tdr(path, work, qualification, [self.importer], output, lambda: False,
                                fmt, imported_geometry=geometry)
                field, = self.inventory(output)["fields"]
                self.assertEqual((field["name"], field["region"], field["unit"], field["raw_values"]),
                                 ("eLifetime", silicon["id"], "s", expected))

    def test_dfise_export_preserves_contacts_after_solver_mesh_binding(self):
        directory = self.work / "bound-solve"
        self.solve(self.source / GRID, directory)
        work, = directory.glob("*_vela")
        qualification = read_json(work / "mesh_qualification.json")
        mesh, geometry = _mesh_geometry(work, qualification)
        for contact in mesh["contacts"]:
            del contact["edge_node_ids"]
        (work / "mesh.json").write_text(json.dumps(mesh), encoding="utf-8")

        final_vtu = directory / read_json(work / "stage_plan.json")["outputs"]["final_vtu"]
        output = directory / "bound.tdr"
        write_final_tdr(final_vtu, work, qualification, [self.importer], output, lambda: False,
                        "hdf5", imported_geometry=geometry)
        self.assert_geometry(geometry, self.inventory(output)["geometry"])

    def test_pn2d_dfise_and_both_tdr_inputs_solve_and_export(self):
        grid = self.source / GRID
        geometry, datasets = self.import_dfise(grid, self.work / "neutral")
        baseline = self.solve(grid, self.work / "dfise-to-hdf5", output_format="hdf5")
        self.assert_geometry(geometry, baseline[2]["geometry"])
        for input_format, output_format in (("hdf5", "ogawa"), ("ogawa", "hdf5")):
            with self.subTest(input_format=input_format, output_format=output_format):
                mesh = self.work / f"input-{input_format}.tdr"
                self.make_input_tdr(geometry, datasets, mesh, input_format)
                self.read_input_tdr(mesh, geometry, datasets)
                result = self.solve(mesh, self.work / f"{input_format}-to-{output_format}",
                                    output_format=output_format)
                self.assert_geometry(geometry, result[2]["geometry"])
                self.assert_solutions(baseline, result)
        result = self.solve(grid, self.work / "dfise-to-ogawa", output_format="ogawa")
        self.assert_geometry(geometry, result[2]["geometry"])
        self.assert_solutions(baseline, result)


class DfiseTdrRoundTrip(TdrFixtures, unittest.TestCase):
    def test_pn2d_and_two_material_dfise_round_trip(self):
        mixed = self.work / "mixed.grd"
        expected_mixed = write_two_material_fixture(mixed)
        pn2d = self.source / GRID
        baseline = self.solve(pn2d, self.work / "original-solve")
        for original in (pn2d, mixed):
            geometry, datasets = self.import_dfise(original, self.work / (original.stem + "-original"))
            if original == mixed:
                self.assert_geometry(expected_mixed, geometry)
            for fmt in TDR_FORMATS:
                with self.subTest(grid=original.stem, format=fmt):
                    tdr = self.work / f"{original.stem}-{fmt}.tdr"
                    self.make_input_tdr(geometry, datasets, tdr, fmt)
                    restored_geometry, restored_data = self.read_input_tdr(tdr, geometry, datasets)
                    returned_grid = self.work / f"back-{original.stem}-{fmt}.grd"
                    write_fixture_dfise(returned_grid, restored_geometry, restored_data)
                    back_geometry, back_data = self.import_dfise(
                        returned_grid, self.work / f"{original.stem}-{fmt}-neutral")
                    self.assert_geometry(geometry, back_geometry)
                    self.assertEqual(back_data, datasets)
                    if original == pn2d:
                        result = self.solve(returned_grid, self.work / f"back-solve-{fmt}")
                        self.assert_solutions(baseline, result)
