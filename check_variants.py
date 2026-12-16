"""Post-build checks on exported meshes. Run after building both variants."""

import unittest

import trimesh as tm

from model import M, X, Y, root, solid


class Variants(unittest.TestCase):
    def test_unmounted(self):
        mesh = tm.load(root / "Nautilus-unmounted.stl")
        self.assertTrue(mesh.is_volume)
        self.assertEqual(mesh.body_count, 1)
        block = solid(mesh)
        # The former post line must pass through material at both ends.
        for height in (6, 155):
            probe = M.cube([6, 6, 6], center=True).translate((X, Y, height))
            self.assertAlmostEqual((block ^ probe).volume(), 216, places=3)
        plug = M.cube([17, 145, 9], center=True).translate((X, 55, 94))
        self.assertAlmostEqual((block ^ plug).volume(), 0, places=5)

    def test_stand(self):
        mesh = tm.load(root / "Nautilus-symfonisk.stl")
        self.assertTrue(mesh.is_volume)
        self.assertEqual(mesh.body_count, 2)
        body = min(mesh.split(), key=lambda m: m.bounds[0, 0])
        post = M.cylinder(120, 9, 9, 64).translate((X, Y, 0))
        self.assertAlmostEqual((solid(body) ^ post).volume(), 0, places=5)
