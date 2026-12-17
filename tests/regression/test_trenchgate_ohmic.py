"""Invariant checks for the contact SG decomposition."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from audit_trenchgate_ohmic import components


class ContactBudget(unittest.TestCase):
    def test_neutral_electron_and_hole_share_the_contact_potential(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for sign in (-1, 1):
                ni = D(5).exp()
                density = D(5 + 2*sign).exp()
                result = components((D(7), D(0)), (density, D(0)), ni, density,
                                    D(7), D(5), (D(104), D(8)), sign > 0)
                self.assertLess(abs(result[0] - (105-sign)), D("1e-65"))
                self.assertLess(max(map(abs, result[3:6])), D("1e-65"))

    def test_offset_change_does_not_change_centered_imbalance(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for electron in (True, False):
                args = ((D(1), D("1e-22")), (D(4), D("1e-21")), D(2), D(3), D(1), D(0))
                full = components(*args, (D(153), D(6)), electron)
                centered = components(*args, (D(3), D(6)), electron)
                self.assertLess(abs(full[-1] - centered[0]), D("1e-65"))
                self.assertGreater(abs(full[5]), D("1e-23"))
                with self.assertRaises(ValueError):
                    components(args[0], (D(0), D(0)), *args[2:], (D(3), D(6)), electron)


if __name__ == "__main__":
    unittest.main()
