"""Physical checks for the independent decimal SG reconstruction."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from audit_trenchgate_contact_sg import edge, reconstruct


class ContactSgAudit(unittest.TestCase):
    def test_equilibrium_and_orientation(self):
        with localcontext() as ctx:
            ctx.prec = 80
            vt = D(".025852")
            n = D("1e19")
            eta = D("0.35")
            p = n * eta.exp()
            drop, imbalance = edge(vt, D(0), eta, n, p)
            self.assertEqual(drop, 0)
            self.assertLess(abs(imbalance), D("1e-75"))
            p += D("0.001")
            self.assertEqual(float(n * eta.exp()), float(p))
            forward = edge(vt, D(0), eta, n, p)[0]
            reverse = edge(vt, eta, D(0), p, n)[0]
            self.assertGreater(forward, 0)
            self.assertLess(abs(forward + reverse), D("1e-58"))
            self.assertEqual(edge(vt, eta, eta, n, n+1)[0], vt)

    def test_affine_gradient_is_independent_of_anchor(self):
        points = [(D(0), D(0)), (D(3), D(0)), (D(1), D(".125"))]
        for _ in range(3):
            values = [2*x - 3*y for x, y in points]
            drops = [v - values[0] for v in values[1:]]
            self.assertEqual(reconstruct(points, drops, D(2)), (4, -6))
            points = points[1:] + points[:1]
        with self.assertRaises(ValueError):
            reconstruct([points[0]] * 3, [0, 0], D(1))


if __name__ == "__main__":
    unittest.main()
