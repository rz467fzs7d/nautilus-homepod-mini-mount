import unittest

import numpy as np
import trimesh as tm

from continuity import SEAM, Y, envelope_tests, failures, metrics, plt


class ContinuityTests(unittest.TestCase):
    def test_smooth(self):
        self.assertEqual(failures(metrics(170 - 0.003 * (Y - SEAM) ** 2)[0]), [])

    def test_seam_step(self):
        self.assertIn("step_mm", failures(metrics(160.0 + 0.4 * (Y > SEAM))[0]))

    def test_kink(self):
        bad = failures(metrics(160.0 + 0.18 * abs(Y - SEAM))[0])
        self.assertIn("tangent_deg", bad)
        self.assertIn("turn_deg", bad)

    def test_curvature(self):
        self.assertIn(
            "curvature_jump", failures(metrics(170.0 + 0.13 * np.sin(2 * Y))[0])
        )

    def test_notch_beyond_old_endpoint(self):
        # A two-sided V at Y=98, outside the former Y<=95 test.
        mesh = tm.creation.box([20, 100, 20]).apply_translation([68, 120, 161])
        cutter = tm.creation.box([30, 2, 2])
        cutter.apply_transform(tm.transformations.rotation_matrix(np.pi / 4, [1, 0, 0]))
        cutter.apply_translation([68, 98, 171.9])
        fig, ax = plt.subplots()
        try:
            self.assertFalse(envelope_tests(mesh, ax)["0"]["failed"])
            bad = envelope_tests(mesh.difference(cutter, engine="manifold"), ax)["0"]
            self.assertTrue(bad["failed"])
            self.assertAlmostEqual(bad["peak_y_mm"], 98.0)
        finally:
            plt.close(fig)

    def test_nonfinite(self):
        self.assertTrue(failures({"step_mm": np.nan}))
