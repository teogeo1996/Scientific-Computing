"""Run with python -m unittest discover -s bipolar."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from analyse import grid, measure, pairs, demo
from methods import find_axis


class AxisTests(unittest.TestCase):
    def setUp(self):
        x, y = grid((64, 64))
        self.flow = 2*x - y
        self.flux = np.ones_like(x)

    def test_linear_field(self):
        row, _, _ = measure(1, self.flow, self.flux, None)
        self.assertAlmostEqual(row['plane_deg'], np.degrees(np.arctan2(-1, 2)))
        self.assertLess(abs(row['axis_deg'] - row['plane_deg']), 0.6)

    def test_frame_change(self):
        reference = find_axis(self.flow, self.flux)
        rotated = find_axis(self.flow, self.flux, inrot=43)
        np.testing.assert_array_equal(reference['score'], rotated['score'])

    def test_sign_and_offset(self):
        reference = find_axis(self.flow, self.flux)
        other = find_axis(10-self.flow, self.flux)
        np.testing.assert_array_equal(reference['score'], other['score'])

    def test_invalid_inputs(self):
        for velocity, flux in [(self.flow, self.flux[:-1]), (self.flow, -self.flux),
                               (self.flux, self.flux), (self.flow*np.nan, self.flux)]:
            with self.assertRaises(ValueError):
                find_axis(velocity, flux)

    def test_join_and_transpose(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            for name, arr in [('LOSVEL_60_3',self.flow), ('FreeFree_60_3',self.flux),
                              ('FreeFree_60_4',self.flux)]:
                np.savetxt(path/(name+'.txt'), arr.T)
            with self.assertWarns(UserWarning):
                result = list(pairs(path, 60))
            self.assertEqual(len(result), 1)
            np.testing.assert_array_equal(result[0][1], self.flow)

    def test_seeded_example(self):
        for item in demo():
            row, _, _ = measure(*item)
            if row['snapshot'] not in (3, 7):
                self.assertLess(abs(row['axis_deg'] - row['injected_deg']), 5)


if __name__ == '__main__':
    unittest.main()
