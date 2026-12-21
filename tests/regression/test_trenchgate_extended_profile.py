"""Controls for the pp59 runner. These tests need no device reference solution."""
import copy
from pathlib import Path
import tempfile
import unittest

from scripts.diagnostics.run_trenchgate_extended_bv import (
    pp59_reference_length_um, prepare, restore_process_coordinates,
)


class ProfileTest(unittest.TestCase):
    def test_cmd_stage_retains_decimal_sweep_operands(self):
        from vela_sdevice.cmd_parser.syntax import SourceNumber

        deck = {"solver": {"temperature_K": SourceNumber("300"), "impact_ionization": {}},
                "contacts": [], "sweep": {"growth_factor": SourceNumber("3.00000000000000001"),
                "external_circuit": {"resistance_ohm_um": 1e13,
                                     "coupled_update_convergence": {"electron_reference_cm3": SourceNumber("1e9")}}}}
        stage = prepare(deck, "millivolt", "equilibrium", 0, .001, "trenchgate_nmos_bv_v2")
        controls = stage["decimal_stage_controls"]["sweep"]
        self.assertEqual(controls["growth_factor"], "3.00000000000000001")
        self.assertEqual(controls["external_circuit.coupled_update_convergence.electron_reference_cm3"], "1e9")
        self.assertNotIn("write_vtk", controls)

    def test_profile_normalizes_before_recording_decimal_controls(self):
        deck = {"solver": {"temperature_K": 300, "impact_ionization": {"sg_vertex_reference_length_um": 1.}},
                "contacts": [], "sweep": {"external_circuit": {"resistance_ohm_um": 1e13}}}
        for profile, expected in (("trenchgate_nmos_bv_v1", 1.),
                                  ("trenchgate_nmos_bv_v2", 33.864920021441314)):
            stage = prepare(deck, "equilibrium", None, 0, 0, profile)
            self.assertEqual(stage["solver"]["extended80_stage_profile"], profile)
            self.assertEqual(stage["solver"]["impact_ionization"]["sg_vertex_reference_length_um"], expected)
            controls = stage["decimal_stage_controls"]["solver"]["slot_source_coefficients"]
            self.assertEqual(float(controls["impact_ionization.sg_vertex_reference_length_um"]), expected)
        self.assertEqual(deck["solver"]["impact_ionization"]["sg_vertex_reference_length_um"], 1.)
        with self.assertRaises(ValueError):
            pp59_reference_length_um(301)

    def test_high_field_cutoff_is_optional_and_keeps_decimal_control(self):
        deck = {"solver": {"temperature_K": 300, "impact_ionization": {}, "mobility": {}},
                "contacts": [], "sweep": {"external_circuit": {"resistance_ohm_um": 1e13}}}
        key = "high_field_cutoff_V_per_cm"
        for cutoff in (None, 1e-12, 1.0):
            if cutoff is not None:
                deck["solver"]["mobility"][key] = cutoff
            stage = prepare(deck, "equilibrium", None, 0, 0, "trenchgate_nmos_bv_v2")
            controls = stage["decimal_stage_controls"]["solver"]["slot_source_coefficients"]
            if cutoff is None:
                self.assertNotIn("mobility." + key, controls)
            else:
                self.assertEqual(float(controls["mobility." + key]), cutoff)

    def test_restore_coordinates_keeps_connectivity_and_rejects_ambiguity(self):
        mesh = {"nodes": [{"id": 0, "x": 0., "y": 0.}, {"id": 1, "x": 1., "y": 0.},
                          {"id": 2, "x": 0., "y": 1.}], "triangles": [{"node_ids": [2, 0, 1]}]}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "process.xy"
            rows = "0 1e-4\n0 0\n0.00010000000000000002 0\n2e-4 2e-4\n"
            path.write_text(rows)
            restore_process_coordinates(mesh, path)
            self.assertEqual(mesh["triangles"][0]["node_ids"], [2, 0, 1])
            self.assertEqual(mesh["nodes"][1]["x"], 1.0000000000000002)
            saved = copy.deepcopy(mesh)
            for bad in (rows + "0 0\n", "0 0\n", "nan 0\n"):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    restore_process_coordinates(mesh, path)
                self.assertEqual(mesh, saved)


if __name__ == "__main__":
    unittest.main()
