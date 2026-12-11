"""Projection fitting and annotation layout arithmetic."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from batoms_figure import project as pj

# Screen-right and screen-up for an isometric-style view of a cubic cell.
COEF = [[10.0, 0.0, 0.0, 100.0], [0.0, -10.0, 7.0, 200.0]]
PROBES = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)]
CELL = ((3.0, 0.0, 0.0), (0.0, 4.0, 0.0), (0.0, 0.0, 5.0))


class FitAffineTest(unittest.TestCase):
    def test_recovers_a_known_map(self):
        pixels = [pj.project(COEF, probe) for probe in PROBES]
        coef = pj.fit_affine(PROBES, pixels)
        self.assertLess(pj.residual(coef, PROBES, pixels), 1e-9)
        self.assertAlmostEqual(
            pj.project(coef, (0.3, 0.2, 0.5))[0], pj.project(COEF, (0.3, 0.2, 0.5))[0]
        )

    def test_rejects_wrong_probe_count(self):
        with self.assertRaises(ValueError):
            pj.fit_affine(PROBES[:3], [(0, 0)] * 3)


class DepthsTest(unittest.TestCase):
    def test_nearer_atoms_have_larger_depth(self):
        atoms = [("A", (0.0, 0.0, 0.0)), ("B", (0.0, 0.0, 0.5))]
        depths = pj.depths(CELL, COEF, atoms)
        self.assertGreater(max(depths), min(depths))

    def test_camera_axis_is_a_unit_vector(self):
        axis = pj.camera_axis(COEF)
        self.assertAlmostEqual(sum(v * v for v in axis), 1.0)


class AxisLettersTest(unittest.TestCase):
    def test_letters_sit_outside_the_spheres(self):
        centres = [pj.project(COEF, (0.0, 0.0, 0.0)), pj.project(COEF, (3.0, 4.0, 5.0))]
        letters = pj.axis_letters(
            CELL, COEF, centres, radius_px=20.0, size=(400, 300), margin=30.0
        )
        self.assertEqual(sorted(letters), ["a", "b", "c"])
        for name, (x, y) in letters.items():
            self.assertTrue(0.0 <= x <= 400.0 and 0.0 <= y <= 300.0, name)

    def test_letter_follows_its_own_axis(self):
        centres = [pj.project(COEF, (0.0, 0.0, 0.0))]
        letters = pj.axis_letters(
            CELL, COEF, centres, radius_px=10.0, size=(600, 400), margin=20.0
        )
        self.assertGreater(letters["a"][0], pj.project(COEF, (3.0, 0.0, 0.0))[0])


class RepresentativesTest(unittest.TestCase):
    def test_skips_occluded_atoms(self):
        depth = [0.0, 5.0]
        centres = [(100.0, 100.0), (101.0, 100.0)]
        picked = pj.visible_representatives(
            ["U1", "U1"], depth, centres, radius_px=20.0
        )
        self.assertEqual(picked, {"U1": 1})

    def test_keeps_the_nearest_free_atom(self):
        depth = [0.0, 5.0]
        centres = [(100.0, 100.0), (300.0, 100.0)]
        picked = pj.visible_representatives(
            ["U1", "U2"], depth, centres, radius_px=20.0
        )
        self.assertEqual(sorted(picked), ["U1", "U2"])


if __name__ == "__main__":
    unittest.main()
