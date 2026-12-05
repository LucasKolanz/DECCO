import unittest
import numpy as np
from gen_recording_verification_plots import align


class RecordingAlignmentTests(unittest.TestCase):
    def test_linear_motion_and_no_extrapolation(self):
        mask, values = align([-1, 0, .5, 2, 3], [0, 1, 2], [[0, 1], [2, 4], [4, 7]])
        np.testing.assert_array_equal(mask, [False, True, True, True, False])
        np.testing.assert_allclose(values, [[0, 1], [1, 2.5], [4, 7]])

    def test_duplicate_times_rejected(self):
        with self.assertRaises(ValueError):
            align([0], [0, 0], [1, 2])

    def test_identical_times_preserve_samples(self):
        _, values = align([0, 1, 2], [0, 1, 2], [1, 7, -2])
        np.testing.assert_array_equal(values, [1, 7, -2])
