"""WP2 regression tests: Sentaurus grid import -> Vela mesh bundle + C2 qualification report."""

from __future__ import annotations

import csv
from decimal import Decimal
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from vela_sdevice import schema_validator as sv  # noqa: E402
from vela_sdevice.cmd_parser.syntax import SourceNumber  # noqa: E402
from vela_sdevice.mesh_import import MeshImportError, _load_tdr, check_electrodes, find_importer, import_grid  # noqa: E402
from vela_sdevice.mesh_import.doping import DopingPolicy  # noqa: E402
from vela_sdevice.mesh_import.finite_metal import qualify, solver_layout  # noqa: E402
from vela_sdevice.mesh_import.ideal_metal import project  # noqa: E402
import run_pn2d_same_mesh_sdevice_vector_export as dfise_writers  # noqa: E402

SCHEMA = sv.load_schema(REPO / "schemas" / "vela.mesh_qualification.v1.schema.json")
TMP_ROOT = REPO / "build" if (REPO / "build").is_dir() else None
RUNNER_SUFFIX = ".exe" if os.name == "nt" else ""
RUNNER_CANDIDATES = [REPO / name / ("vela_example_runner" + RUNNER_SUFFIX)
                     for name in ("build", "build-release")]

# 3x2 node strip on [0,2]x[0,1] um: four right triangles, cathode on x=0, anode on x=2.
NODES = {0: (0.0, 0.0), 1: (1.0, 0.0), 2: (2.0, 0.0), 3: (0.0, 1.0), 4: (1.0, 1.0), 5: (2.0, 1.0)}
TRIANGLES = [(0, 1, 4), (0, 4, 3), (1, 2, 5), (1, 5, 4)]
CONTACTS = {"cathode": [0, 3], "anode": [2, 5]}
DOPING = {0: (1e17, 0.0), 1: (1e17, 0.0), 2: (0.0, 2e17), 3: (1e17, 0.0), 4: (1e17, 0.0), 5: (0.0, 2e17)}

class IdealMetalTests(unittest.TestCase):
    def test_gate_at_internal_oxide_edge_is_owned_by_the_semiconductor(self):
        model = {
            "coords": dict(enumerate([(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1), (3, 0), (3, 1)])),
            "triangles": [{"id": i, "region_id": i, "node_ids": ids}
                          for i, ids in enumerate([[0, 1, 2], [1, 2, 3], [4, 5, 6], [5, 6, 7]])],
            "regions": [{"id": i, "name": str(i), "material": name, "cell_ids": [i]}
                        for i, name in enumerate(("SiO2", "Si", "Aluminum", "Si"))],
            "by_kind": {"triangle": 4},
            "contacts": [{"name": "control", "edge_node_ids": [[1, 2]]},
                         {"name": "source", "edge_node_ids": [[5, 6]]}],
            "doping": [],
        }
        reduced, report = project(model, {"work_functions_eV": {"Aluminum": 4.1}}, {"Si"})
        self.assertEqual(report["semiconductor_gate_contacts"], ["control"])
        self.assertEqual(len(reduced["coords"]), 7)
        self.assertEqual(reduced["field_geometry"],
                         {"extra_nodes": [[2, 0]], "extra_triangles": [[7, 4, 5]]})
        self.assertEqual(reduced["contacts"][0]["adjacent_regions"], {1})

    def test_parallel_branches_share_terminal_and_keep_blocking_nodes_separate(self):
        cells = [(0, 1, 2), (1, 2, 3), (0, 2, 4), (5, 6, 7), (6, 7, 8), (5, 7, 9)]
        model = {
            "coords": {i: (i, i % 3) for i in range(10)},
            "triangles": [{"id": i, "region_id": i, "node_ids": ids} for i, ids in enumerate(cells)],
            "regions": [{"id": i, "name": str(i), "material": name, "cell_ids": [i]}
                        for i, name in enumerate(("W", "Si", "SiO2", "W", "Si", "SiO2"))],
            "by_kind": {"triangle": len(cells)},
            "contacts": [{"name": "drain", "edge_node_ids": [[0, 1], [5, 6]]}],
            "doping": [{"node_id": i, "donors_cm3": i, "acceptors_cm3": 0} for i in range(10)],
        }
        reduced, report = project(model, {"work_functions_eV": {"W": SourceNumber("4.250000000000000001")}}, {"Si"})
        self.assertEqual(report["removed_cells"], 2)
        self.assertEqual(report["terminals"], ["drain", "drain"])
        self.assertEqual(reduced["contacts"][0]["edge_node_ids"], [[1, 2], [6, 7]])
        self.assertEqual(reduced["contacts"][1]["node_ids"], [0, 5])
        self.assertEqual(report["blocking_contacts"], [{
            "name": "__ideal_metal_0", "terminal": "drain", "work_function_eV": 4.25,
            "decimal_work_function_eV": "4.250000000000000001"}])
        self.assertEqual(reduced["doping"], model["doping"])
        # An internal Si/metal edge can anchor the very same terminal.
        model["contacts"][0]["edge_node_ids"] = [[1, 2], [5, 6]]
        internal, _ = project(model, {"work_functions_eV": {"W": 4.25}}, {"Si"})
        self.assertEqual(internal["contacts"][0], reduced["contacts"][0])
        model["contacts"][0]["edge_node_ids"] = [[0, 2], [5, 6]]
        with self.assertRaisesRegex(ValueError, "one semiconductor side"):
            project(model, {"work_functions_eV": {"W": 4.25}}, {"Si"})
        model["contacts"][0]["edge_node_ids"] = [[0, 1]]
        with self.assertRaisesRegex(ValueError, "floating conductor"):
            project(model, {"work_functions_eV": {"W": 4.25}}, {"Si"})


class FiniteMetalTests(unittest.TestCase):
    def setUp(self):
        connectivity = [(0, 1, 2), (2, 1, 3), (0, 2, 4), (0, 4, 5), (6, 7, 8)]
        materials = ("Aluminum", "Si", "Tungsten", "SiO2", "Aluminum")
        self.model = {
            "triangles": [{"id": i, "region_id": i, "node_ids": nodes}
                          for i, nodes in enumerate(connectivity)],
            "regions": [{"id": i, "name": f"r{i}", "material": mat, "cell_ids": [i]}
                        for i, mat in enumerate(materials)],
            "contacts": [{"name": "drain", "edge_node_ids": [[0, 1], [6, 7]]}],
        }
        values = {"resistivity_273K_ohm_cm": "2.45e-6", "temperature_coefficient_per_K": "0.0045",
                  "temperature_coefficient2_per_K2": "0", "work_function_eV": "4.25"}
        self.spec = {"materials": {name: {**values, "sources": dict.fromkeys(values, "fixture")}
                                  for name in ("Aluminum", "Tungsten")}}

    def test_native_faces_and_components(self):
        result = qualify(self.model, self.spec, {"Si"})
        self.assertEqual([c["terminal"] for c in result["components"]], ["drain", "drain"])
        self.assertEqual(result["counts"]["cells"], 3)
        self.assertEqual(result["counts"]["faces"]["metal_metal"], 1)
        self.assertEqual(result["counts"]["faces"]["metal_semiconductor"], 1)
        self.assertEqual(result["counts"]["faces"]["metal_dielectric"], 1)
        self.assertEqual(result["counts"]["faces"]["pad"], 2)
        silicon_face = next(f for f in result["faces"] if f["kind"] == "metal_semiconductor")
        self.assertEqual(silicon_face["nodes"], [1, 2])
        self.assertEqual(silicon_face["other_cell"], 1)

    def test_missing_conductor_and_unconnected_branch(self):
        tungsten = self.spec["materials"].pop("Tungsten")
        with self.assertRaisesRegex(ValueError, r"region r2 \(Tungsten\)"):
            qualify(self.model, self.spec, {"Si"})
        self.spec["materials"]["Tungsten"] = tungsten
        self.model["contacts"][0]["edge_node_ids"].pop()
        with self.assertRaisesRegex(ValueError, r"component .*r4.*needs one terminal"):
            qualify(self.model, self.spec, {"Si"})

    def test_layout_preserves_contact_vertex_and_active_cell_correspondence(self):
        result = qualify(self.model, self.spec, {"Si"})
        full_nodes = [{"id": i, "x": i / 4, "y": i % 2} for i in range(9)]
        source = [0, 1, 2, 3, 4, 5]
        full_mesh = {"nodes": full_nodes, "triangles": self.model["triangles"]}
        device = {"nodes": [{**full_nodes[i], "id": n} for n, i in enumerate(source)],
                  "triangles": [{"id": n, "node_ids": list(self.model["triangles"][i]["node_ids"])}
                                for n, i in enumerate((1, 3))]}
        layout = solver_layout(result, full_mesh, device, "300")
        self.assertEqual(len(layout["coordinates_um"]), 7)
        self.assertEqual(layout["triangles"][0]["resistivity_ohm_cm"], "0.000002747675")
        self.assertEqual({(entry["device_node"], entry["ohmic"]) for entry in layout["interface"]},
                         {(1, True), (2, True), (0, False), (4, False)})
        device["triangles"][0]["node_ids"] = [1, 2, 3]
        with self.assertRaisesRegex(ValueError, "device triangle 0"):
            solver_layout(result, full_mesh, device, "300")


# Hand-written two-material grid with one obtuse triangle (node 2 sits close to the base 0-1).
OBTUSE_GRD = """DF-ISE text

Info {
  version = 1.1
  type = grid
  dimension = 2
  nb_vertices = 5
  nb_edges = 8
  nb_faces = 0
  nb_elements = 5
  nb_regions = 3
  regions = [ "R.Si" "R.Ox" "gate" ]
  materials = [ Silicon Oxide Contact ]
}

Data {
  CoordSystem {
    translate = [ 0 0 0 ]
    transform = [ 1 0 0 0 1 0 0 0 1 ]
  }

  Vertices (5) {
 0.0 0.0
 1.0 0.0
 0.5 0.2
 0.0 1.0
 1.0 1.0
  }

  Edges (8) {
 0 1
 1 2
 2 0
 2 3
 3 0
 1 4
 4 2
 4 3
  }

  Locations (8) {
eiiieiei
  }

  Elements (5) {
 2 0 1 2
 2 -3 3 4
 2 -2 5 6
 2 -7 7 -4
 1 3 4
  }

  Region ("R.Si") {
    material = Silicon
    Elements (1) {
 0
    }
  }

  Region ("R.Ox") {
    material = Oxide
    Elements (3) {
 1 2 3
    }
  }

  Region ("gate") {
    material = Contact
    Elements (1) {
 4
    }
  }
}
"""

OBTUSE_DAT = """DF-ISE text

Info {
  version = 1.0
  type = dataset
  dimension = 2
  nb_vertices = 5
  nb_edges = 8
  nb_faces = 0
  nb_elements = 5
  nb_regions = 3
  datasets = [ "DopingConcentration" ]
  functions = [ DopingConcentration ]
}

Data {
  Dataset ("DopingConcentration") {
    function = DopingConcentration
    type = scalar
    dimension = 1
    location = vertex
    validity = [ "R.Si" ]
    Values (5) {
 1e16
 1e16
 -5e15
 0
 0
    }
  }
}
"""


def write_strip_fixture(directory: Path, nodes=NODES) -> Path:
    doping_csv = directory / "vela_doping.csv"
    with doping_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["node_id", "donors_cm3", "acceptors_cm3"])
        for node_id, (donors, acceptors) in DOPING.items():
            writer.writerow([node_id, repr(donors), repr(acceptors)])
    grd = directory / "strip_msh.grd"
    grd.write_text(dfise_writers.render_dfise_grid(nodes, TRIANGLES, CONTACTS), encoding="utf-8")
    grd.with_suffix(".dat").write_text(dfise_writers.render_dfise_doping(NODES, TRIANGLES, CONTACTS, doping_csv),
                                       encoding="utf-8")
    return grd


def read_doping(path: Path) -> dict:
    with path.open(newline="", encoding="utf-8") as handle:
        return {int(r["node_id"]): (float(r["donors_cm3"]), float(r["acceptors_cm3"])) for r in csv.DictReader(handle)}


def runner() -> Path | None:
    override = os.environ.get("VELA_EXAMPLE_RUNNER")
    if override:
        return Path(override) if Path(override).is_file() else None
    for candidate in RUNNER_CANDIDATES:
        if candidate.is_file():
            return candidate
    return None


class DfiseImportTest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="wp2_mesh_", dir=TMP_ROOT)
        self.tmp = Path(self._tmp.name)

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def test_strip_fixture_round_trips_and_validates(self) -> None:
        grd = write_strip_fixture(self.tmp)
        out = self.tmp / "out"
        report = import_grid(grd, out)
        self.assertEqual([], sv.collect_errors(SCHEMA, report))
        self.assertEqual([], sv.collect_errors(SCHEMA, json.loads((out / "mesh_qualification.json").read_text())))
        mesh = json.loads((out / "mesh.json").read_text(encoding="utf-8"))
        self.assertEqual(len(NODES), len(mesh["nodes"]))
        self.assertEqual([[NODES[n["id"]][0], NODES[n["id"]][1]] for n in mesh["nodes"]],
                         [[n["x"], n["y"]] for n in mesh["nodes"]])
        self.assertEqual(sorted(sorted(t) for t in TRIANGLES), sorted(sorted(t["node_ids"]) for t in mesh["triangles"]))
        for tri in mesh["triangles"]:
            p = [mesh["nodes"][i] for i in tri["node_ids"]]
            area2 = (p[1]["x"] - p[0]["x"]) * (p[2]["y"] - p[0]["y"]) - (p[2]["x"] - p[0]["x"]) * (p[1]["y"] - p[0]["y"])
            self.assertGreater(area2, 0.0, "triangles must be counter-clockwise")
        self.assertEqual([("R.Si", "Si")], [(r["name"], r["material"]) for r in mesh["regions"]])
        contacts = {c["name"]: c for c in mesh["contacts"]}
        self.assertEqual({"Cathode": [0, 3], "Anode": [2, 5]}, {k: v["node_ids"] for k, v in contacts.items()})
        self.assertEqual(1, len(contacts["Cathode"]["edge_node_ids"]))
        self.assertEqual(DOPING, read_doping(out / "doping.csv"))
        # report content
        self.assertEqual("dfise", report["source"]["format"])
        self.assertEqual("strip_msh.dat", report["source"]["companion_file"])
        self.assertEqual({"min": [0.0, 0.0], "max": [2.0, 1.0]}, report["bounding_box_um"])
        self.assertEqual(6, report["nodes"]["count"])
        self.assertEqual(4, report["elements"]["count"])
        self.assertEqual(4, report["elements"]["by_kind"]["triangle"])
        self.assertEqual(2, report["elements"]["by_kind"]["line"])
        self.assertEqual(["Si"], report["materials"])
        self.assertEqual([("Cathode", 2, 1), ("Anode", 2, 1)],
                         [(c["name"], c["node_count"], c["edge_count"]) for c in report["contacts"]])
        self.assertAlmostEqual(90.0, report["angles"]["max_deg"], places=9)
        self.assertEqual(0, report["angles"]["obtuse_element_count"])
        self.assertTrue(report["qualification"]["non_obtuse"])
        self.assertTrue(report["qualification"]["coordinates_plausible"])
        self.assertEqual("barycentric", report["qualification"]["recommended_node_volume_policy"])
        self.assertEqual(["PhosphorusActiveConcentration", "BoronActiveConcentration"], report["doping"]["source_fields"])
        self.assertFalse(report["doping"]["net_only"])

    def test_near_right_angles_use_the_geometry_qualification_tolerance(self) -> None:
        tolerance = 1.7453292519943296e-12
        for shift, expected in [(0.0, True), (-0.5 * tolerance, True), (0.5 * tolerance, True),
                                (-2.0 * tolerance, True), (2.0 * tolerance, False)]:
            with self.subTest(shift=shift):
                nodes = {i: (x + shift * y, y) for i, (x, y) in NODES.items()}
                grd = write_strip_fixture(self.tmp, nodes)
                report = import_grid(grd, self.tmp / "out")
                self.assertEqual(expected, report["qualification"]["non_obtuse"])
                self.assertEqual(expected, report["angles"]["obtuse_element_count"] == 0)
                if shift > 0.0:
                    self.assertGreater(report["angles"]["max_deg"], 90.0)

    def test_electrode_check(self) -> None:
        grd = write_strip_fixture(self.tmp)
        report = import_grid(grd, self.tmp / "out")
        result = check_electrodes(report, ["Anode", "Cathode", "gate"])
        self.assertEqual([True, True, False], [r["matched"] for r in result])
        self.assertEqual(result, report["qualification"]["electrodes_checked"])
        self.assertEqual([], sv.collect_errors(SCHEMA, report))

    def test_dfise_decimal_doping_preserves_text_into_production_csv(self) -> None:
        grd = self.tmp / "decimal.grd"
        donor = "1.000000000000000000867361737988403547205962240695953369140625"
        grd.write_text(OBTUSE_GRD.replace(" 1.0 1.0", f" {donor} 1.0", 1), encoding="utf-8")
        grd.with_suffix(".dat").write_text(OBTUSE_DAT.replace("1e16", donor, 1), encoding="utf-8")
        report = import_grid(grd, self.tmp / "wide", decimal_doping=True, decimal_coordinates=True)
        self.assertEqual([], sv.collect_errors(SCHEMA, report))
        self.assertEqual("decimal", report["doping"]["number_encoding"])
        self.assertEqual("decimal", report["coordinate_unit"]["number_encoding"])
        mesh = json.loads((self.tmp / "wide" / "mesh.json").read_text())
        self.assertTrue(any(donor in node["coordinate_literals"] for node in mesh["nodes"]))
        with (self.tmp / "wide" / "doping.csv").open(newline="", encoding="utf-8") as file:
            self.assertEqual(donor, next(csv.DictReader(file))["donors_cm3"])
        legacy = import_grid(grd, self.tmp / "legacy")
        self.assertNotIn("number_encoding", legacy["doping"])
        self.assertNotIn("number_encoding", legacy["coordinate_unit"])
        self.assertEqual(1., read_doping(self.tmp / "legacy" / "doping.csv")[0][0])

    def test_obtuse_two_material_grid_is_reported_not_rejected(self) -> None:
        grd = self.tmp / "obtuse_msh.grd"
        grd.write_text(OBTUSE_GRD, encoding="utf-8")
        grd.with_suffix(".dat").write_text(OBTUSE_DAT, encoding="utf-8")
        report = import_grid(grd, self.tmp / "out")
        self.assertEqual([], sv.collect_errors(SCHEMA, report))
        self.assertEqual(1, report["angles"]["obtuse_element_count"])
        self.assertFalse(report["qualification"]["non_obtuse"])
        self.assertTrue(report["qualification"]["allow_obtuse"])
        self.assertEqual(["Si", "SiO2"], report["materials"])
        self.assertEqual([("R.Si", "Si", 1), ("R.Ox", "SiO2", 3)],
                         [(r["name"], r["material"], r["element_count"]) for r in report["regions"]])
        self.assertEqual("Oxide", report["regions"][1]["source_material"])
        self.assertEqual([{"name": "gate", "node_count": 2, "edge_count": 1, "adjacent_materials": ["SiO2"]}],
                         report["contacts"])
        self.assertTrue(report["doping"]["net_only"])
        doping = read_doping(self.tmp / "out" / "doping.csv")
        self.assertEqual((1e16, 0.0), doping[0])
        self.assertEqual((0.0, 5e15), doping[2])
        mesh = json.loads((self.tmp / "out" / "mesh.json").read_text(encoding="utf-8"))
        self.assertEqual(1, mesh["contacts"][0]["region_id"])

    def test_process_doping_functions_preserve_compensated_species(self):
        grd = self.tmp / "process.grd"
        grd.write_text(OBTUSE_GRD)
        net = OBTUSE_DAT.replace('"DopingConcentration"', '"NetActive"')
        block = net[net.index("  Dataset ("):net.rindex("}")]
        def species(label, function, values):
            return block.replace("NetActive", label).replace("DopingConcentration", function).replace(
                "1e16\n 1e16\n -5e15", values)
        donor = species("PActive", "PhosphorusActiveConcentration", "3e16\n 3e16\n 1e15")
        acceptor = species("BActive", "BoronActiveConcentration", "2e16\n 2e16\n 6e15")
        dat = grd.with_suffix(".dat")
        contents = net[:net.rindex("}")] + donor + acceptor + "}"
        dat.write_text(contents)
        policy = DopingPolicy.from_inputs("auto", False, [])
        out = self.tmp / "process"
        import_grid(grd, out, doping_policy=policy)
        doping = read_doping(out / "doping.csv")
        self.assertEqual((3e16, 2e16), doping[0])
        self.assertEqual((1e15, 6e15), doping[2])
        dat.write_text(contents.replace("6e15", "7e15"))
        with self.assertRaisesRegex(MeshImportError, "inconsistent"):
            import_grid(grd, out, doping_policy=policy)

    def test_auto_doping_uses_net_or_total_before_reported_aggregates(self):
        grd = self.tmp / "compensated.grd"
        grd.write_text(OBTUSE_GRD)
        dat = grd.with_suffix(".dat")
        net = OBTUSE_DAT
        block = net[net.index("  Dataset ("):net.rindex("}")]
        aggregate = "".join(block.replace("DopingConcentration", name) for name in
                            ("DonorConcentration", "AcceptorConcentration"))
        auto = DopingPolicy.from_inputs("auto", False, [])
        dat.write_text(net[:net.rindex("}")] + aggregate + "}")
        out = self.tmp / "split"
        report = import_grid(grd, out, doping_policy=auto)
        self.assertEqual(report["doping"]["resolution"]["regions"]["R.Si"]["mode"], "net_split")
        self.assertEqual(read_doping(out / "doping.csv")[2], (0., 5e15))
        total = block.replace("DopingConcentration", "TotalConcentration").replace(
            "1e16\n 1e16\n -5e15", "3e16\n 3e16\n 7e15")
        dat.write_text(net[:net.rindex("}")] + total + "}")
        report = import_grid(grd, out, doping_policy=auto)
        self.assertEqual(report["doping"]["resolution"]["regions"]["R.Si"]["mode"], "net_and_total")
        self.assertEqual(read_doping(out / "doping.csv")[2], (1e15, 6e15))
        dat.write_text(net[:net.rindex("}")] + total.replace("7e15", "4e15") + "}")
        with self.assertRaisesRegex(MeshImportError, "smaller"):
            import_grid(grd, out, doping_policy=auto)

    def test_auto_doping_respects_species_registry_and_explicit_net_recompute(self):
        registry = self.tmp / "datexcodes.txt"
        registry.write_text("""Datasets {
          XConcentration { doping = donor (
             active = XActiveConcentration
             material = Silicon
          ) }
          XChemicalConcentration { doping = donor (
             active = XActiveConcentration
             material = Silicon
          ) }
          YConcentration { doping = acceptor }
        }""")
        fields = {"XConcentration": [30.], "XActiveConcentration": [12.],
                  "YConcentration": [7.], "DopingConcentration": [2.]}
        auto = DopingPolicy.from_inputs("auto", False, [registry])
        with self.assertRaisesRegex(ValueError, "inconsistent DopingConcentration"):
            auto.resolve(fields, [0], "R.Si", "Silicon", 0.)
        forced = DopingPolicy.from_inputs("auto", True, [registry])
        self.assertEqual(forced.resolve(fields, [0], "R.Si", "Silicon", 0.),
                         ([(12., 7.)], "species", ["XActiveConcentration", "YConcentration"]))
        self.assertEqual(forced.resolve(fields, [0], "R.Poly", "PolySilicon", 0.)[0], [(0., 7.)])
        fallback = DopingPolicy.from_inputs("auto", False, [])
        with self.assertRaisesRegex(ValueError, "unclassified concentration"):
            fallback.resolve(fields, [0], "R.Si", "Silicon", 0.)

    def test_auto_doping_propagates_operand_precision_through_net_subtraction(self):
        fields = {
            "ArsenicActiveConcentration": [1.060653112817907e18],
            "BoronActiveConcentration": [9.999999999999986e17],
            "DopingConcentration": [6.065311281791048e16],
            "AbsDopingConcentration": [6.065311281791048e16],
            "Log10AbsDopingConcentration": [16.782853107],
        }
        policy = DopingPolicy.from_inputs("auto", False, [])
        pairs, mode, _ = policy.resolve(fields, [153], "R.Substrate", "Silicon", 0.)
        self.assertEqual(pairs, [(fields["ArsenicActiveConcentration"][0],
                                  fields["BoronActiveConcentration"][0])])
        self.assertEqual(mode, "species")
        fields["DopingConcentration"][0] += 1e8
        with self.assertRaisesRegex(ValueError, "inconsistent DopingConcentration"):
            policy.resolve(fields, [153], "R.Substrate", "Silicon", 0.)

    def test_missing_dat_and_bad_extension(self) -> None:
        grd = write_strip_fixture(self.tmp)
        grd.with_suffix(".dat").unlink()
        with self.assertRaises(MeshImportError) as ctx:
            import_grid(grd, self.tmp / "out")
        self.assertEqual("E304", ctx.exception.message_id)
        other = self.tmp / "x.xyz"
        other.write_text("nothing", encoding="utf-8")
        with self.assertRaises(MeshImportError) as ctx:
            import_grid(other, self.tmp / "out")
        self.assertEqual("E114", ctx.exception.message_id)
        with self.assertRaises(MeshImportError) as ctx:
            import_grid(self.tmp / "absent.grd", self.tmp / "out")
        self.assertEqual("E302", ctx.exception.message_id)

    def test_tdx_regional_doping_and_interface_points(self) -> None:
        fixture = REPO / "reference_tcad" / "sdevice_check_only"
        manifest = json.loads((fixture / "manifest.json").read_text(encoding="utf-8"))
        reference = manifest["grids"]["bvmethods_sentaurus2018"]["equivalence"]
        out = self.tmp / "regional"
        report = import_grid(fixture / "n1_msh.grd", out)
        self.assertEqual(reference["nodes"], report["nodes"]["count"])
        self.assertEqual(reference["triangles"], report["elements"]["count"])
        self.assertEqual(reference["contact_edges"], {c["name"]: c["edge_count"] for c in report["contacts"]})
        self.assertFalse(report["doping"]["net_only"])
        self.assertEqual(["ArsenicActiveConcentration", "BoronActiveConcentration"],
                         report["doping"]["source_fields"])
        mesh = json.loads((out / "mesh.json").read_text(encoding="utf-8"))
        self.assertEqual(7, len(mesh["interfaces"]))
        doping = read_doping(out / "doping.csv")
        # Match the independently read TDR donor and acceptor vectors, in global
        # vertex order and rounded below the precision of the TDX text export.
        values = "".join("{:.10e},{:.10e}\n".format(*doping[n]) for n in range(reference["nodes"]))
        self.assertEqual(reference["solver_doping_sha256_11_significant_digits"],
                         hashlib.sha256(values.encode("ascii")).hexdigest())

    def test_quadrilateral_grid_is_rejected(self) -> None:
        grd = self.tmp / "quad_msh.grd"
        text = OBTUSE_GRD.replace(" 2 0 1 2\n", " 3 0 1 2 -5\n")
        grd.write_text(text, encoding="utf-8")
        grd.with_suffix(".dat").write_text(OBTUSE_DAT, encoding="utf-8")
        with self.assertRaises(MeshImportError) as ctx:
            import_grid(grd, self.tmp / "out")
        self.assertEqual("E402", ctx.exception.message_id)
        self.assertIn("quadrilaterals=1", ctx.exception.message)

    def test_reported_tdr_widens_binary_source_before_assembly(self):
        tdr = self.tmp / "wide.tdr"
        tdr.write_bytes(b"HDF5")
        model = {"coords": {0: (0.1, -0.2)}, "doping": [
            {"node_id": 0, "donors_cm3": 1e16 + 4, "acceptors_cm3": 1e16}]}
        with (patch("vela_sdevice.mesh_import.find_importer", return_value=["importer"]),
              patch("vela_sdevice.mesh_import.subprocess.run") as run,
              patch("vela_sdevice.mesh_import._load_export_dir", return_value=model)):
            run.return_value.returncode = 0
            result = _load_tdr(tdr, None, self.tmp, doping_policy=DopingPolicy.from_inputs("reported", False, ()),
                               decimal_coordinates=True, decimal_doping=True)
        self.assertTrue(result["decimal_doping"])
        self.assertEqual(result["coordinate_literals"][0], [str(Decimal.from_float(x)) for x in (0.1, -0.2)])
        first, = result["doping"]
        self.assertEqual(first["donors_cm3"] - first["acceptors_cm3"], Decimal(4))

    def test_tdr_without_importer_fails_closed(self) -> None:
        tdr = self.tmp / "x_msh.tdr"
        tdr.write_bytes(b"\x89HDF\r\n\x1a\n" + b"\x00" * 16)
        if find_importer(None) is not None:
            self.skipTest("a sentaurus_import executable is available; the no-importer path is not exercised here")
        with self.assertRaises(MeshImportError) as ctx:
            import_grid(tdr, self.tmp / "out")
        self.assertEqual("E402", ctx.exception.message_id)

    def test_cli_exit_codes(self) -> None:
        grd = write_strip_fixture(self.tmp)
        env = {**os.environ, "PYTHONPATH": str(REPO / "scripts")}
        proc = subprocess.run([sys.executable, "-m", "vela_sdevice.mesh_import", str(grd), str(self.tmp / "cli_out")],
                              capture_output=True, text=True, env=env, cwd=str(REPO))
        self.assertEqual(0, proc.returncode, proc.stderr)
        self.assertEqual(SCHEMA["$id"], json.loads(proc.stdout)["schema"])
        proc = subprocess.run([sys.executable, "-m", "vela_sdevice.mesh_import", str(self.tmp / "nope.grd"), str(self.tmp / "o")],
                              capture_output=True, text=True, env=env, cwd=str(REPO))
        self.assertEqual(3, proc.returncode)
        self.assertIn("E302", proc.stderr)

    def test_runner_loads_generated_mesh(self) -> None:
        exe = runner()
        if exe is None:
            self.skipTest("vela_example_runner not built; mesh.json load smoke test skipped")
        grd = write_strip_fixture(self.tmp)
        out = self.tmp / "out"
        import_grid(grd, out)
        deck = {
            "simulation_type": "poisson",
            "mesh_file": "mesh.json",
            "output_vtk": "poisson.vtk",
            "scaling": {"mode": "unit_scaling"},
            "doping": [{"region": "R.Si", "donors": 1e17, "acceptors": 0.0}],
            "contacts": [{"name": "Cathode", "bias": 0.0}, {"name": "Anode", "bias": 0.0}],
            "runtime_log": {"enabled": False},
        }
        (out / "smoke.json").write_text(json.dumps(deck, indent=2), encoding="utf-8")
        env = dict(os.environ)
        if os.name == "nt":
            env["Path"] = r"D:\msys64\ucrt64\bin;D:\msys64\usr\bin;" + os.environ.get("Path", "")
        proc = subprocess.run([str(exe), "--config", "smoke.json"], cwd=str(out), capture_output=True, text=True, env=env)
        self.assertEqual(0, proc.returncode, proc.stdout[-2000:] + proc.stderr[-2000:])
        self.assertTrue((out / "poisson.vtk").is_file())


if __name__ == "__main__":
    unittest.main()
