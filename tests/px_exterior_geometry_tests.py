#!/usr/bin/env python3
"""Check boundary attachment against independently constructed panel/wall examples."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'tools'))
from build_px_coupling_domain import exterior_join, inside_boundary_edge_disk


class ExteriorJoinTests(unittest.TestCase):
    def setUp(self):
        # Axis endpoint, torch wall, entrance panel, chamber wall, outlet axis.
        self.vertices = [[-.4, 0.], [-.4, .05], [0., .05], [0., .2],
                         [0., .4], [.1, .5], [.2, .55], [1., .55], [1., 0.]]
        self.chain = list(range(len(self.vertices)))

    def test_refinement_cloud_clears_fixed_boundary_edges(self):
        midpoints = np.array([[0., 0.], [3., 0.]])
        radii_squared = np.array([1., .25])
        # Diameter edges [-1,1] and [2.5,3.5] on the horizontal axis.
        for point in ([0., .5], [3., .25], [.5, .5]):
            self.assertTrue(inside_boundary_edge_disk(point, midpoints, radii_squared))
        for point in ([0., 1.], [1., 0.], [3., .5], [2., 0.], [0., 2.]):
            self.assertFalse(inside_boundary_edge_disk(point, midpoints, radii_squared))


    def test_panel_intersection_snaps_to_nearest_endpoint(self):
        index, radius, cut = exterior_join(self.vertices, self.chain, .35, .15)
        self.assertEqual(index, 4)
        self.assertEqual(radius, .4)
        self.assertEqual(cut, 'radius')

    def test_downstream_intersection_supports_radii_beyond_panel(self):
        for radius in (.6, .8):
            index, actual, cut = exterior_join(self.vertices, self.chain, radius, .14)
            self.assertEqual(index, 5)
            self.assertEqual(actual, radius)
            self.assertEqual(cut, 'downstream')
            self.assertGreater(actual, self.vertices[index][1])

    def test_first_intersection_wins_when_both_cuts_cross_same_edge(self):
        # On the diagonal wall, r=.48 occurs before z=.09.
        index, actual, cut = exterior_join(self.vertices, self.chain, .48, .09)
        self.assertEqual(index, 5)
        self.assertAlmostEqual(actual, .5)
        self.assertEqual(cut, 'radius')

    def test_invalid_or_nonintersecting_cuts_rejected(self):
        for radius, downstream in ((0., .1), (.5, -.4), (2., 2.), (.48, .06)):
            with self.assertRaises(ValueError):
                exterior_join(self.vertices, self.chain, radius, downstream)

    def test_snapping_does_not_modify_original_vertices(self):
        original = np.asarray(self.vertices).copy()
        exterior_join(self.vertices, self.chain, .8, .14)
        np.testing.assert_array_equal(original, self.vertices)


if __name__ == '__main__':
    unittest.main()
