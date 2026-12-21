"""Small numerical checks for the projection pipeline."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from project import project, toy_grid, view


class ProjectionTests(unittest.TestCase):
    def test_geometry(self):
        for angle in range(0, 91, 15):
            normal, north = view(angle)
            self.assertAlmostEqual(np.linalg.norm(normal), 1)
            self.assertAlmostEqual(np.dot(normal, north), 0)
        np.testing.assert_allclose(view(90)[0], [1, 0, 0], atol=1e-12)

    def test_paper_convention(self):
        np.testing.assert_allclose(view(0, "paper")[0], [-1, 0, 0], atol=1e-12)
        np.testing.assert_allclose(view(90, "paper")[0], [0, 0, 1], atol=1e-12)

    def test_lobes(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            project(toy_grid(), [0, 90], 96, 1, out, 0, False)
            side, end = [np.loadtxt(out / f"FreeFree_{a}_0.txt") for a in (0, 90)]
            self.assertEqual(side.shape, (96, 96))
            self.assertGreater(side.max(), 0)
            self.assertGreater(end.max(), 1.8 * side.max())
            self.assertAlmostEqual(end.sum()/side.sum(), 1, delta=.05)


if __name__ == "__main__":
    unittest.main()
