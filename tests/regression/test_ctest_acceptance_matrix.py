"""Coverage and evidence provenance for the CTest inventory utility."""
from pathlib import Path
import tempfile
import unittest

from scripts.diagnostics.ctest_acceptance_matrix import cases, stage_record


class AcceptanceMatrixTests(unittest.TestCase):
    def test_registration_is_independent_of_execution(self):
        tests = [{"name": "off", "properties": [{"name": "DISABLED", "value": True}]},
                 {"name": "skip"}, {"name": "fail"}, {"name": "missing"}, {"name": "ok"}]
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "results.xml"
            file.write_text('<testsuite><testcase name="skip"><skipped/></testcase>'
                            '<testcase name="fail" status="run"><failure/></testcase>'
                            '<testcase name="ok" status="run"/></testsuite>', encoding="utf-8")
            result = {key: status for key, status, _ in cases(tests, file)}
        self.assertEqual(result["off"], "disabled")
        self.assertEqual(result["skip"], "skipped")
        self.assertEqual(result["fail"], "failed")
        self.assertEqual(result["ok"], "passed")
        self.assertEqual(result["missing"], "not-observed")
        self.assertEqual(result["pn2d_ci_bv"], "not-registered")

    def test_native_auto_does_not_promote_diagnostics(self):
        circuit = dict(solver="coupled_newton", load_line_convergence_mode="enforce")
        deck = dict(solver=dict(method="newton", coupled_operator="bvmethods_tri3_qf",
                                carrier_row_convergence=dict(mode="enforce")),
                    sweep=dict(external_circuit=circuit))
        row = stage_record(deck, [{"converged": "1", "newton_convergence_reason":
                                  "native_approx_update_correction_reverted"}])
        self.assertEqual(row["carrier_configured"], "enforce")
        self.assertEqual(row["carrier_effective"], "report")
        self.assertEqual(row["load_effective"], "report")
        self.assertEqual(row["closure_effective"], "off")
        self.assertEqual(row["correction_reverted"], 1)
        circuit.update(physical_acceptance_mode="enforce", load_line_convergence_mode="off")
        row = stage_record(deck, [])
        self.assertEqual(row["carrier_effective"], "enforce")
        self.assertEqual(row["load_effective"], "off")
        self.assertEqual(row["stop_counts"], "{}")
