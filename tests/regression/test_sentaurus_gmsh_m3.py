"""M3 refinement field DAG and complete PN2D preprocessing tests."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from sentaurus_device_ir import SdeParseError, parse_sde_device_ir  # noqa: E402
from sentaurus_gmsh_backend import GmshBackendError, validate_m3_device_ir  # noqa: E402
from sentaurus_ir_v2 import migrate_device_ir_v1  # noqa: E402
from tests.regression.gmsh_test_runtime import require_gmsh_runtime  # noqa: E402

FIXTURE = REPO / "tests" / "fixtures" / "sentaurus_gmsh_m3" / "m3_refinement_sde.cmd"
PN2D = REPO / "reference_tcad" / "pn2d_sentaurus2022_oracle" / "input" / "pn2d_sde.cmd"


def parse_ir(path: Path) -> dict:
    return migrate_device_ir_v1(parse_sde_device_ir(path))


class M3RefinementUnitTest(unittest.TestCase):
    def _ir(self, text: str) -> dict:
        with tempfile.TemporaryDirectory(prefix="vela_m3_ir_") as tmp:
            path = Path(tmp) / "case.cmd"
            path.write_text(text, encoding="utf-8")
            return parse_ir(path)

    def test_fixture_freezes_polygon_and_maxlenint_semantics(self) -> None:
        ir = parse_ir(FIXTURE)
        validate_m3_device_ir(ir)
        self.assertTrue(ir["capability_manifest"]["provenance_complete"])
        windows = {item["name"]: item for item in ir["mesh_control"]["windows"]}
        self.assertEqual("polygon", windows["Polygon.Window"]["shape"])
        self.assertEqual(4, len(windows["Polygon.Window"]["points"]))
        function = ir["mesh_control"]["refinement_functions"][0]
        self.assertEqual("MaxLenInt", function["function"])
        self.assertEqual(["R.Si", "R.Ox"], function["interface"])
        self.assertEqual(0.03, function["value"])
        self.assertEqual(1.5, function["factor"])
        self.assertTrue(function["double_side"])
        self.assertTrue(function["use_region_names"])

    def test_maxlenint_default_factor_and_material_names(self) -> None:
        ir = self._ir("""
(sdegeo:create-rectangle (position 0 0 0) (position 1 1 0) "Silicon" "R.Si")
(sdegeo:create-rectangle (position 1 0 0) (position 2 1 0) "Oxide" "R.Ox")
(sdedr:define-refeval-window "W" "Rectangle" (position 0 0 0) (position 2 1 0))
(sdedr:define-refinement-size "Ref" 0.2 0.2 0.05 0.05)
(sdedr:define-refinement-placement "Ref.Place" "Ref" "W")
(sdedr:define-refinement-function "Ref" "MaxLenInt" "Silicon" "Oxide" 0.02)
""")
        validate_m3_device_ir(ir)
        function = ir["mesh_control"]["refinement_functions"][0]
        self.assertIsNone(function["factor"])
        self.assertFalse(function["double_side"])
        self.assertFalse(function["use_region_names"])

    def test_region_maxtransdiff_function_is_supported(self) -> None:
        ir = self._ir("""
(sdegeo:create-rectangle (position 0 0 0) (position 1 1 0) "Silicon" "R.Si")
(sdedr:define-refinement-size "Ref" 0.2 0.2 0.05 0.05)
(sdedr:define-refinement-region "Ref.Place" "Ref" "R.Si")
(sdedr:define-refinement-function
  "Ref" "DopingConcentration" "MaxTransDiff" 1)
""")
        function = ir["mesh_control"]["refinement_functions"][0]
        self.assertEqual("DopingConcentration", function["variable"])
        self.assertEqual("MaxTransDiff", function["function"])
        validate_m3_device_ir(ir)
        function["variable"] = "UnknownConcentration"
        with self.assertRaises(GmshBackendError) as context:
            validate_m3_device_ir(ir)
        self.assertEqual("maxtransdiff-subset", context.exception.details["capability"])

    def test_adaptive_mesh_checks_directional_spacing_after_doping_converges(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        from sentaurus_adaptive import remesh
        from sentaurus_gmsh_backend import _qualify_m3_refinement

        # An initial mesh can satisfy the doping criterion everywhere while
        # missing the thin layer's Y spacing. Use fixed triangles, not a BAMG seed.
        ir = self._ir("""
(sdegeo:create-rectangle (position 0 0 0) (position 0.1 0.001 0) "Silicon" "R.Si")
(sdedr:define-refinement-size "Bulk" 0.1 0.1 0.01 0.01)
(sdedr:define-refinement-region "Bulk.Place" "Bulk" "R.Si")
(sdedr:define-refinement-function "Bulk" "DopingConcentration" "MaxTransDiff" 1)
(sdedr:define-refinement-size "Thin" 0.1 0.0005 0.01 0.00025)
(sdedr:define-refinement-region "Thin.Place" "Thin" "R.Si")
""")
        points = {1: (0., 0., 0.), 2: (.1, 0., 0.), 3: (.1, .001, 0.), 4: (0., .001, 0.)}
        triangles = [[1, 2, 3], [1, 3, 4]]
        dag = {"nodes": [], "schema": "test", "root_field_tag": 1}

        def get_nodes(*_):
            return list(points), [v for p in points.values() for v in p], []

        def replace_mesh(gmsh, updated, split, *_):
            points.update(updated)
            triangles[:] = split[1]
            return {}

        def quality():
            nodes = [{"vela_id": i, "x": p[0], "y": p[1]} for i, p in points.items()]
            return _qualify_m3_refinement(None, ir, nodes, [{"node_ids": t} for t in triangles], dag)

        gmsh = SimpleNamespace(
            logger=SimpleNamespace(write=lambda message: None),
            model=SimpleNamespace(mesh=SimpleNamespace(getNodes=get_nodes),
                                  getEntities=lambda dim=2: [(2, 1)] if dim == 2 else []))
        self.assertEqual("failed", quality()["status"])
        with patch("sentaurus_gmsh_backend._triangles_for_surface",
                   side_effect=lambda *_: list(enumerate(triangles))), \
             patch("sentaurus_adaptive._replace_mesh", side_effect=replace_mesh):
            with self.assertRaisesRegex(GmshBackendError, "iteration budget"):
                remesh(gmsh, ir, dag, .2, max_iterations=0)
            with self.assertRaisesRegex(GmshBackendError, "node budget"):
                remesh(gmsh, ir, dag, .2, max_nodes=4)
            report = remesh(gmsh, ir, dag, .2)
            self.assertGreater(report["rounds"][0]["placement_marked_edges"], 0)
            self.assertEqual("passed", quality()["status"])
            self.assertEqual(0, remesh(gmsh, ir, dag, .2)["remesh_iterations"])
        area = 0.
        for tri in triangles:
            a, b, c = [points[i] for i in tri]
            signed = ((b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1])) / 2
            self.assertGreater(signed, 0.)
            area += signed
        self.assertAlmostEqual(.0001, area)

    def test_polygon_requires_closed_counterclockwise_vertices(self) -> None:
        for points in (
            "(list (position 0 0 0) (position 1 0 0) (position 0 1 0))",
            "(list (position 0 0 0) (position 0 1 0) (position 1 0 0) (position 0 0 0))",
        ):
            with self.subTest(points=points):
                with tempfile.TemporaryDirectory(prefix="vela_m3_polygon_fail_") as tmp:
                    path = Path(tmp) / "bad.cmd"
                    path.write_text(
                        f'(sdedr:define-refeval-window "P" "Polygon" {points})\n',
                        encoding="utf-8",
                    )
                    with self.assertRaises(SdeParseError):
                        parse_sde_device_ir(path)


class M3GmshIntegrationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        sources = require_gmsh_runtime()
        cls.wrapper = sources.wrapper
        cls.library = sources.library
        cls.executable = sources.executable

    def _run(self, source: Path, output: Path, runtime: Path) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                sys.executable, str(REPO / "scripts" / "sentaurus_gmsh_pipeline.py"),
                "--sde", str(source), "--output-dir", str(output),
                "--runtime-dir", str(runtime), "--gmsh-python", str(self.wrapper),
                "--gmsh-library", str(self.library),
                "--gmsh-executable", str(self.executable), "--mesh-size", "0.25",
                "--capability-level", "M3",
            ],
            cwd=REPO, text=True, capture_output=True, check=False,
        )

    def test_refinement_fixture_roundtrips_field_dag_and_maxlenint(self) -> None:
        with tempfile.TemporaryDirectory(prefix="vela_gmsh_m3_refinement_") as tmp:
            root = Path(tmp)
            output = root / "output"
            completed = self._run(FIXTURE, output, root / "runtime")
            self.assertEqual(0, completed.returncode, completed.stderr)
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            qualification = manifest["mesh_qualification"]["refinement"]
            self.assertEqual("M3", manifest["milestone"])
            self.assertEqual("passed", manifest["cross_format"]["status"])
            self.assertEqual("passed", qualification["status"])
            self.assertEqual(4, len(qualification["placements"]))
            self.assertTrue(all(item["passed"] for item in qualification["placements"]))
            self.assertEqual(1, len(qualification["max_len_int"]))
            self.assertTrue(qualification["max_len_int"][0]["passed"])
            reports = {item["name"]: item for item in qualification["placements"]}
            self.assertLess(
                reports["Line.Ref.Place"]["p95_edge_component"][0],
                reports["Polygon.Ref.Place"]["p95_edge_component"][0],
            )
            dag = json.loads((output / "refinement_field_dag.json").read_text(
                encoding="utf-8"))
            self.assertEqual("MinAniso", dag["nodes"][-1]["kind"])
            self.assertEqual("Gmsh MathEvalAniso/Distance/MinAniso with BAMG", dag["engine"])
            self.assertTrue(any(item["id"].startswith("maxlenint:") and
                                item["kind"] == "MathEvalAniso" for item in dag["nodes"]))

    def test_complete_pn2d_preprocessing_meets_cross_format_and_quality_contracts(self) -> None:
        with tempfile.TemporaryDirectory(prefix="vela_gmsh_m3_pn2d_") as tmp:
            root = Path(tmp)
            output = root / "output"
            completed = self._run(PN2D, output, root / "runtime")
            self.assertEqual(0, completed.returncode, completed.stderr)
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            quality = manifest["mesh_qualification"]
            self.assertEqual("passed", manifest["cross_format"]["status"])
            self.assertEqual("passed", quality["refinement"]["status"])
            self.assertGreater(quality["node_count"], 900)
            self.assertGreater(quality["cell_count"], 1800)
            self.assertEqual(1, quality["connected_components"])
            placements = {item["name"]: item for item in quality["refinement"]["placements"]}
            self.assertEqual([0.01, 0.02],
                             placements["Junction.Mesh.Place"]["requested_max_spacing"])
            self.assertTrue(placements["Junction.Mesh.Place"]["passed"])
            bundle = json.loads((output / "mesh_field_bundle.json").read_text(encoding="utf-8"))
            self.assertEqual(7, bundle["gmsh"]["options"]["Mesh.Algorithm"])
            self.assertEqual(1000, bundle["gmsh"]["options"]["Mesh.AnisoMax"])
            self.assertEqual({"Anode", "Cathode"},
                             {item["name"] for item in bundle["contacts"]})


if __name__ == "__main__":
    unittest.main()
