"""Pixel-level lineage conflicts and allowed marker co-labels."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform"))
from native_structure_objects import adjudicate


class NativeStructureOverlapTest(unittest.TestCase):
    def test_marker_pairs_compete_as_one_blood_assignment(self):
        # Columns cover blood coexpression alone, each lineage winning,
        # an ambiguous boundary, and a high-scoring ineligible CD34 marker.
        masks = {
            "nerve": np.array([[0, 1, 1, 1, 1, 1]], bool),
            "cd31": np.array([[1, 1, 1, 1, 0, 1]], bool),
            "cd34": np.array([[1, 1, 1, 1, 1, 0]], bool),
            "pdpn": np.array([[0, 1, 1, 1, 1, 0]], bool),
            "collagen": np.ones((1, 6), bool),
        }
        scores = {
            "nerve": np.array([[0, 2, 1, 1, 1, 2]]),
            "cd31": np.array([[1, 1, 1, 1, 0, 1]]),
            "cd34": np.array([[1, 1, 3, 1, 0.5, 99]]),
            "pdpn": np.array([[0, 1, 1, 3, 1.05, 0]]),
        }

        contested, ties = adjudicate(masks, scores)

        self.assertEqual(contested.sum(), 5)
        self.assertEqual(ties, 1)
        for key, expected in {
            "nerve": [0, 1, 0, 0, 0, 1],
            "cd31": [1, 0, 1, 0, 0, 0],
            "cd34": [1, 0, 1, 0, 0, 0],
            "pdpn": [0, 0, 0, 1, 0, 0],
            "collagen": [1, 1, 1, 1, 1, 1],
        }.items():
            np.testing.assert_array_equal(masks[key], [expected])


if __name__ == "__main__":
    unittest.main()
