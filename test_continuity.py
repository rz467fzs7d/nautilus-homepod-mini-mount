import unittest

import numpy as np

from continuity import SEAM, Y, failures, metrics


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

    def test_nonfinite(self):
        self.assertTrue(failures({"step_mm": np.nan}))
