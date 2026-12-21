"""Electrical extraction on the same samples as the field comparison."""
import unittest

from scripts.run_trenchgate_nmos_ci import electrical_metrics


def curve(bias, current):
    return [dict(bias=x, actual_A_per_um=y, reference_A_per_um=y) for x, y in zip(bias, current)]


class TerminalTest(unittest.TestCase):
    def test_gate_width_and_slope(self):
        vth, gm = electrical_metrics("idvg", curve([0, 2, 4], [0, 1.e-7, 2.e-7]))
        self.assertAlmostEqual(vth["actual"], 1.2)
        self.assertAlmostEqual(gm["actual"], .025)

    def test_ron_uses_the_current_difference(self):
        ron, = electrical_metrics("idvd", curve([0, .5], [1.e-6, 3.e-6]))
        self.assertAlmostEqual(ron["actual"], .5)

    def test_diode_has_no_mos_width_multiplier(self):
        vf, = electrical_metrics("diode", curve([1, 2], [0, 2.e-4]))
        self.assertEqual(vf["actual"], 1.5)

    def test_breakdown_uses_inner_voltage_and_first_crossing(self):
        review = [dict(region="Silicon_1", inner=x, innerEP=x) for x in (48, 47, 46)]
        rows = curve([1000, 2000, 3000], [1.e-10, 3.e-10, 4.e-10])
        bv, = electrical_metrics("bvds", rows[:2], review[:2])
        self.assertAlmostEqual(bv["reference"], 47.5)
        with self.assertRaisesRegex(ValueError, "first BVDS crossing"):
            electrical_metrics("bvds", rows, review)
        with self.assertRaisesRegex(ValueError, "Unbracketed"):
            electrical_metrics("bvds", rows[:1], review[:1])
