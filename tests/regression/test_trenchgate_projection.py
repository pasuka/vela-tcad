"""Physical invariants for offline silicon SG current diagnostics."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from audit_trenchgate_projection import Q, edge_currents, reconstruct


class Projection(unittest.TestCase):
    def test_zero_drive_with_density_gradient(self):
        for electron in (True, False):
            flux = edge_currents(np.array([[1e8, 1e18, 1e15]]), np.ones((1, 3)),
                                 np.array([100.]), np.ones((1, 3)), electron)
            np.testing.assert_array_equal(flux, np.zeros((1, 3)))

    def test_uniform_density_linear_drive_and_single_active_edge(self):
        for electron in (True, False):
            for order in ([0, 1, 2], [2, 1, 0], [1, 2, 0]):
                xy = np.array([[0., 0.], [3., 0.], [0., 4.]])[order]
                step = np.roll(xy, -1, axis=0) - xy
                length = np.linalg.norm(step, axis=1)
                tangent = (step / length[:, None])[None, :, :]
                gradient = np.array([0.1, -0.05])
                expected = -Q * 1e16 * 500 * gradient * 1e4
                flux = edge_currents(np.full((1, 3), 1e16), (xy @ gradient)[None, :],
                                     np.array([500.]), length[None, :], electron)
                active = (length == 5).astype(float)
                area = active + np.roll(active, 1)
                methods, one = reconstruct(tangent, flux, area[None, :], active[None, :], 0.)
                self.assertTrue(one[0])
                for key in ("box", "angle"):
                    np.testing.assert_allclose(methods[key][0], expected, rtol=1e-13)
                direction = tangent[0, active.argmax()]
                np.testing.assert_allclose(methods["box_tangent"][0],
                                           direction * (direction @ expected), rtol=1e-13)
                with self.assertRaises(ValueError):
                    reconstruct(tangent, flux, area[None, :], active[None, :], 1.)


if __name__ == "__main__":
    unittest.main()
