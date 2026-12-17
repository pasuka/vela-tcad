"""Offline invariants for the TrenchGate SG precision audit."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts" / "diagnostics"))
from audit_trenchgate_sg_precision import project, support, trace_stats


class PrecisionAudit(unittest.TestCase):
    def test_obtuse_vertex_under_rotation(self):
        pts = [(0.0, 0.0), (3.0, 0.0), (1.0, 0.125)]
        for index in (2, 1, 0):
            self.assertEqual(support(pts, 4.0)[0], index)
            pts = pts[1:] + pts[:1]

    def test_exact_tie_keeps_first(self):
        pts = [(0.0, 1.0), (4.0, 0.0), (0.0, -1.0)]
        i, scores = support(pts, 1.0)
        self.assertEqual(scores[0], scores[2])
        self.assertEqual(i, 0)
        with self.assertRaises(ValueError):
            support(pts[:2] + [pts[0]], 1.0)

    def test_source_coordinates_and_projection(self):
        # One metal-only node is removed, two interface vertices are retained.
        raw = [(0., 0.), (0., -1.e-4), (1.e-4, 0.), (0., 1.e-4)]
        nodes = [dict(id=i, x=x * 1.e4, y=y * 1.e4) for i, (x, y) in enumerate(raw)]
        nodes[-1]["y"] = math.nextafter(1.0, math.inf)
        full = dict(nodes=nodes, regions=[dict(id=0, material="Si"), dict(id=1, material="Aluminum")],
                    triangles=[dict(region_id=0, node_ids=[0, 2, 3]),
                               dict(region_id=1, node_ids=[0, 1, 2])])
        small = dict(nodes=[dict(nodes[k], id=i) for i, k in enumerate((0, 2, 3))])
        self.assertEqual(project(full, small, raw), [(0., 0.), (1., 0.), (0., 1.)])
        with self.assertRaises(ValueError):
            project(full, small, raw[::-1])

    def test_sub_ulp_change_and_protected_update(self):
        row = dict(slot=0, before=1., low=0., dx=2.**-55, alpha=1.,
                   candidate=1., after=1., tail=2.**-55)
        stats = trace_stats([row, dict(row, slot=1, dx=-2., candidate=0.01, after=0.01, tail=0.)])
        self.assertEqual(stats["max_candidate_error_ulp"], 0.125)
        self.assertEqual(stats["max_pair_error_ulp"], 0.)
        self.assertEqual(stats["improved"], 1)
        self.assertEqual(stats["other"], 1)
        with self.assertRaises(ValueError):
            trace_stats([dict(row, tail=float("nan"))])


if __name__ == "__main__":
    unittest.main()
