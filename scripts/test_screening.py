import unittest
from itertools import permutations

import numpy as np

from screening import screen


class ScreeningTest(unittest.TestCase):
    def test_partial_ties_and_random_against_enumeration(self):
        g = np.array([0., 2., 2., -1.])
        for scores in ([2, 1, 1, 1], [0, 0, 0, 0], [1, 1, 2, 2]):
            orders = [p for p in permutations(range(4))
                      if [scores[i] for i in p] == sorted(scores, reverse=True)]
            results = screen(g, np.array(scores), wt=1, start=0)
            for k, row in enumerate(results, 1):
                draws = np.array([g[list(p[:k])] for p in orders])
                best = draws.max(axis=1)
                np.testing.assert_allclose(row, [
                    best.mean(), (best > 1).mean(), (best == 2).mean(),
                    (best >= 1.8).mean(), (best > 0).mean(), (best >= 1).mean(),
                    (draws > 1).mean()], atol=1e-14)

    def test_no_improvement_is_not_a_success(self):
        outcomes = screen(np.array([1., 2.]), np.array([1, 0]), wt=2, start=2)
        np.testing.assert_array_equal(outcomes[:, 0], [-1, 0])
        self.assertTrue(np.isnan(outcomes[:, 3]).all())
        self.assertEqual(outcomes[-1, 1], 0)
        self.assertEqual(outcomes[-1, 5], 1)
