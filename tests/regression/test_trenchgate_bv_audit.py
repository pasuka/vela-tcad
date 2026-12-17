"""Check that load-line diagnostics do not change the reported stop current."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_trenchgate_bv import audit_sweep, read_accepted


class LoadLineAudit(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "stage03.csv"

    def save(self, diagnostics):
        with self.path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["converged", "series_resistance_ohm_um", "current_contact",
                             "outer_voltage_V", "inner_voltage_V", "current_total_A_per_um",
                             "validation_diagnostics"])
            for d in diagnostics:
                writer.writerow([1, 1e13, "drain", 2048, 48, 2e-10, json.dumps(d)])

    def test_report_stops_while_direct_circuit_misses_load_line(self):
        self.save([{"actual_load_line_residual_V": -0.001,
                    "directed_circuit_current_A_per_um": 1.999999e-10}])
        points, audit = audit_sweep(self.path)
        self.assertEqual(points.tolist(), read_accepted(self.path, False).tolist())
        self.assertAlmostEqual(audit["first_crossing"][2], 1e-4)
        self.assertEqual(audit["load_error_source"], "circuit")
        self.assertAlmostEqual(audit["max_abs_report_backsub_V"], 0)
        self.assertAlmostEqual(audit["max_abs_load_error_V"], 0.001)
        self.assertLess(audit["max_abs_circuit_check_difference_V"], 1e-12)

    def test_legacy_report_and_snapshot(self):
        self.save([{}])
        with self.path.open("a") as stream:
            stream.write("1,1e13,drain,2")
        points, audit = audit_sweep(self.path, True)
        self.assertEqual(len(points), 1)
        self.assertEqual(audit["load_error_source"], "reported_current_only")

    def test_missing_or_nonfinite_residual_is_not_a_pass(self):
        for diagnostics in ([{"actual_load_line_residual_V": 0.1}, {}],
                            [{"directed_circuit_current_A_per_um": "nan"}]):
            self.save(diagnostics)
            with self.assertRaises(ValueError):
                audit_sweep(self.path)


if __name__ == "__main__":
    unittest.main()
