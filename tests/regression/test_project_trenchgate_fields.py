"""Check the TrenchGate silicon cell-to-vertex mobility projection."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from project_trenchgate_fields import project


class MobilityProjection(unittest.TestCase):
    def run_probe(self, height):
        # Cell 0 has area 1, cell 2 has area height. Reverse order and
        # winding, with an interleaved non-silicon cell at the shared edge.
        mesh = {
            "nodes": [{"x": x, "y": y} for x, y in
                      [(0, 0), (2, 0), (0, 1), (0, -height), (1, 1)]],
            "regions": [{"name": "Silicon_1", "material": "Si", "cell_ids": [2, 0]}],
            "triangles": [{"node_ids": t} for t in [[0, 1, 2], [1, 2, 4], [0, 1, 3]]],
        }
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "box.csv"
            with path.open("w") as f:
                f.write("cell_id,node_id,measure_m2,electron_mobility_m2_V_s,hole_mobility_m2_V_s\n")
                for cid in [1, 0, 2]:
                    for node in reversed(mesh["triangles"][cid]["node_ids"]):
                        f.write(f"{cid},{node},1e-12,{[0.01, 3., 0.05][cid]},0.02\n")
            return project(mesh, boxes=path)

    def test_smaller_triangle_contributes_more(self):
        fields = self.run_probe(3)
        np.testing.assert_array_equal(fields["projected_id"], [0, 1, 2, 3])
        np.testing.assert_allclose(fields["e_inverse_area_mu_cm2_Vs"], [200, 200, 100, 500])
        np.testing.assert_allclose(fields["h_inverse_area_mu_cm2_Vs"], 200)
        np.testing.assert_allclose(fields["e_cell_mu_cm2_Vs"], [300, 300, 100, 500])

    def test_zero_area_rejected(self):
        with self.assertRaisesRegex(ValueError, "silicon triangle area"):
            self.run_probe(0)


if __name__ == "__main__":
    unittest.main()
