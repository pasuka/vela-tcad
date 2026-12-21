import json
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from compare_trenchgate_nmos_fields import CONTRACT, REQUIRED, metrics


class FieldChecks(unittest.TestCase):
    def setUp(self):
        self.cfg = json.loads(CONTRACT.read_text(encoding="utf8"))
        self.assertEqual(set(self.cfg["fields"]), REQUIRED)

    def check(self, name, actual, expected):
        return metrics(name, np.asarray(actual), np.asarray(expected),
                       self.cfg["fields"][name], self.cfg["density_floor_cm3"])

    def test_density_floor_and_active_region(self):
        r = self.check("eDensity", [[100001.], [1.02e16]], [[1.], [1.e16]])
        self.assertEqual(r["active"], 1)
        self.assertEqual(r["failed"], 1)
        self.assertEqual(r["worst_index"], 1)
        self.assertAlmostEqual(r["peak_ratio"], 2.)

    def test_magnitude_does_not_hide_reversed_vector(self):
        r = self.check("ElectricField", [[-1.e5, 0., 0.]], [[1.e5, 0.]])
        self.assertEqual(r["status"], "fail")
        self.assertEqual(r["l2"], 2.)
        r = self.check("ElectricField", [[-1.e5, 0., 0.]], [[1.e5]])
        self.assertEqual(r["components"], 1)
        self.assertEqual(r["status"], "pass")
        with self.assertRaises(ValueError):
            self.check("ElectricField", [[1.]], [[1., 0.]])

    def test_zero_reference_retains_absolute_gate(self):
        r = self.check("AvalancheGeneration", [[2.e12], [0.]], [[0.], [0.]])
        self.assertEqual(r["failed"], 1)
        self.assertIsNone(r["l2"])

    def test_invalid_input_is_not_a_pass(self):
        for x in [0., -1., np.inf, np.nan]:
            with self.assertRaises(ValueError):
                self.check("hDensity", [[x]], [[1.]])
        with self.assertRaises(ValueError):
            self.check("eDensity", [], [])


class PreparedDeckChecks(unittest.TestCase):
    def test_copy_sets_only_the_two_requested_controls(self):
        from tempfile import TemporaryDirectory
        from prepare_trenchgate_nmos_dc import prepare

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, output = root / "in", root / "out"
            source.mkdir()
            regions = [{"name": n, "material": "Si"} for n in ("Silicon_1", "PolySilicon_1")]
            (source / "mesh.json").write_text(json.dumps({"regions": regions}))
            (source / "doping.csv").write_text("node_id")
            (source / "materials.json").write_text("{}")
            deck = {
                "format_version": 2, "simulation_type": "dc_sweep",
                "mesh_file": "mesh.json", "node_doping_file": "doping.csv",
                "materials_file": "materials.json",
                "contacts": [{"name": n} for n in ("gate", "drain", "source")],
                "solver": {
                    "mobility": {"edge_averaging": "element_box_phumob"},
                    "region_resolved_interface_assembly": {"transport_edge_geometry": "element_box"},
                    "state_variables": "potential_density", "carrier_statistics": {"model": "boltzmann"},
                    "population_update_convergence": {"digits": 6},
                },
                "sweep": {"mode": "iv", "vtk_format": "vtu", "contact": "gate"},
                "discretization": {"poisson_charge_volume_policy": "material_local_box"},
            }
            for i in range(5):
                deck["sweep"]["contact"] = "gate" if i < 4 else "drain"
                (source / f"simulation_stage{i:02d}.json").write_text(json.dumps(deck))
            before = {p.name: p.read_bytes() for p in source.iterdir()}
            prepare(source, output)
            self.assertEqual(before, {p.name: p.read_bytes() for p in source.iterdir()})
            for i in range(5):
                name = f"simulation_stage{i:02d}.json"
                after = json.loads((output / name).read_text())
                self.assertEqual(after["solver"].pop("recombination_volume_policy"), "material_local_box")
                if i == 4:
                    self.assertIs(after["sweep"].pop("vtk_box_transport"), True)
                self.assertEqual(after, json.loads(before[name]))
            with self.assertRaises(FileExistsError):
                prepare(source, output)
            deck["solver"]["recombination_volume_policy"] = "material_local_circumcentric"
            (source / name).write_text(json.dumps(deck))
            with self.assertRaises(ValueError):
                prepare(source, root / "bad")
            self.assertFalse((root / "bad").exists())


if __name__ == "__main__":
    unittest.main()
