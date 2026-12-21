import unittest
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import minimum_spanning_tree
from analyse import measure, examples


class TestMST(unittest.TestCase):
    def test_square(self):
        edges, s = measure([[0,0],[1,0],[1,1],[0,1]])
        self.assertEqual(len(edges), 3)
        self.assertAlmostEqual(s['m_bar'], 1.5)
        self.assertAlmostEqual(s['s_bar'], np.sqrt(np.pi)*(4+2*np.sqrt(2))/6)

    def test_independent_implementation(self):
        for _, p in examples():
            edges, s = measure(p)
            self.assertEqual(len(edges), len(p)-1)
            self.assertAlmostEqual(s['tree_pc'], minimum_spanning_tree(cdist(p,p)).sum())

    def test_invariance(self):
        for _, p in examples():
            _, a = measure(p)
            _, b = measure(p[::-1] @ np.array([[0,-3],[3,0]]) + [1,2])
            for key in ('m_bar','s_bar'):
                self.assertAlmostEqual(a[key], b[key])

    def test_invalid(self):
        for p in ([[1,1],[1,1],[2,3]], [[0,0],[1,1],[2,2]], [[0,1],[1,2],[np.nan,3]]):
            with self.assertRaises(ValueError):
                measure(p)


if __name__ == '__main__':
    unittest.main()
