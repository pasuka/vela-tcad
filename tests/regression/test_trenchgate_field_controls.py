import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from diagnostics.trenchgate_field_controls import avalanche_review, electric_field


class FieldControls(unittest.TestCase):
    def test_sign_units_region_and_offset(self):
        xy = [[0, 0], [1, 0], [1, 1], [0, 1], [2, .5]]
        # Node 4 participates in geometry only. The Si potential is affine.
        potential = np.array([0, 2, -1, -3])
        p = np.stack([potential, potential + 7])
        for t in ([[0, 1, 2], [0, 2, 3], [1, 4, 2]],
                  [[3, 2, 0], [1, 0, 2], [4, 1, 2]]):
            field = electric_field(xy, t, [0, 1], p)
            np.testing.assert_allclose(field, np.tile([-2.e4, 3.e4], (2, 4, 1)))

    def test_diagonal_potential_and_interface(self):
        xy = [[0, 0], [1, 0], [1, 1], [0, 1], [2, .5]]
        cells = [[0, 1, 2], [0, 2, 3], [1, 4, 2]]
        v = [0, 0, 1, 0]
        # At the square corner the two sides have equal support. The diagonal
        # sees two half boxes, giving Ex = Ey = -2/7 V per micrometer.
        f = electric_field(xy, cells[:2], [0, 1], v)
        np.testing.assert_allclose(f[0], [-2.e4/7, -2.e4/7])
        g = electric_field(xy, cells, [0, 1], v)
        self.assertGreater(np.linalg.norm(f[2] - g[2]), 1)
        np.testing.assert_allclose(f[0], g[0])

    def test_invalid_geometry(self):
        with self.assertRaises(ValueError):
            electric_field([[0, 0], [1, 0], [2, 0]], [[0, 1, 2]], [0], [0, 1, 2])

    def test_dual_reference_is_not_a_waiver(self):
        rule = dict(absolute=1.e12, relative=.05)
        review = avalanche_review([4.e13, 4.e13, 1.e12], [0]*3, [4.e13, 0, 0],
                                  [4.e13, 0, 0], rule)
        np.testing.assert_array_equal(review["dp_failed"], [True, True, False])
        np.testing.assert_array_equal(review["precision_sensitive"], [True, False, False])
        np.testing.assert_array_equal(review["review"], [True, True, False])
        for invalid in ([], [np.nan], [-1], [0, 1]):
            with self.assertRaises(ValueError):
                avalanche_review([0], [0], [0], invalid, rule)


if __name__ == "__main__":
    unittest.main()
