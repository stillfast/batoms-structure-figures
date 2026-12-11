"""Structure input, face replication and site tagging."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from batoms_figure import structure as st
from batoms_figure.config import Site

BCC = [("Fe", (0.0, 0.0, 0.0)), ("Fe", (0.5, 0.5, 0.5))]


class ReplicateTest(unittest.TestCase):
    def test_cell_only(self):
        self.assertEqual(len(st.replicate(BCC, (False, False, False))), 2)

    def test_all_faces(self):
        self.assertEqual(len(st.replicate(BCC, (True, True, True))), 9)

    def test_two_directions(self):
        self.assertEqual(len(st.replicate(BCC, (False, True, True))), 5)

    def test_tags_are_kept(self):
        tags = {tag for tag, _ in st.replicate(BCC, (True, True, True))}
        self.assertEqual(tags, {"Fe"})


class PeriodicDistanceTest(unittest.TestCase):
    def test_wraps_around_the_cell(self):
        self.assertAlmostEqual(st.periodic_distance((0.1, 0, 0), (0.9, 0, 0)), 0.2)

    def test_identical_positions(self):
        self.assertAlmostEqual(
            st.periodic_distance((0.3, 0.7, 0.1), (0.3, 0.7, 0.1)), 0.0
        )


class AssignSitesTest(unittest.TestCase):
    def setUp(self):
        self.sites = (
            Site(
                code="U1",
                name="U-I",
                wyckoff="2a",
                color=(0, 0, 0),
                atoms=((0.0, 0.0, 0.0), (0.5, 0.5, 0.5)),
            ),
            Site(
                code="U2",
                name="U-II",
                wyckoff="4g",
                color=(1, 1, 1),
                atoms=((0.25, 0.75, 0.0),),
            ),
        )

    def test_tags_match_the_orbit(self):
        atoms = [("U", (0.0, 0.0, 0.0)), ("U", (0.25, 0.75, 0.0))]
        self.assertEqual(
            [tag for tag, _ in st.assign_sites(atoms, self.sites)], ["U1", "U2"]
        )

    def test_unmatched_atom_keeps_its_symbol(self):
        atoms = [("U", (0.1, 0.2, 0.3))]
        self.assertEqual(st.assign_sites(atoms, self.sites), atoms)


if __name__ == "__main__":
    unittest.main()
