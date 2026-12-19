"""Checks using small complete enumerations, no Jester data needed."""

from itertools import combinations, permutations, product
import unittest

import numpy as np
from numpy.testing import assert_allclose

from ceiling import counts, empirical_opportunity, menu, per_query, upper_bound
from gauge import D, context_values, hist, pick, user_utilities
from panel import ising, raw3, space, tables, tag3


class CheckPanel(unittest.TestCase):
    def test_group_bias_correction(self):
        x = np.array([[0., 1., 0.], [1., 1., 1.], [1., 1., 0.],
                      [1., 0., 1.], [0., 0., 0.], [1., 1., 1.]])
        m = x.T @ x / len(x)
        for sizes in (np.array([2, 2, 2]), np.array([1, 2, 3]), np.array([1, 1, 4])):
            out = []
            for perm in permutations(range(len(x))):
                groups = np.add.reduceat(x[list(perm)], np.cumsum(sizes)-sizes)
                out.append(tag3(m, groups, sizes))
            assert_allclose(np.mean(out, axis=0), raw3(x), atol=1e-12)

    def test_bound_extremum(self):
        d, t, bet, alpha = 3, 1, 0.12, .2
        x = space(d)[[2, 0, 6, 7, 6, 1, 7, 3, 0, 6, 1, 4, 6, 7]]
        reference = np.array([[0, 0], [1, 0], [0, 1]])
        _, win, loss = counts(x, reference, t)
        g = -win*np.log1p(-bet) - loss*np.log1p(bet)
        oracle = best = 0.
        bounds_by_size = np.zeros(d) - np.inf
        for a in product((0, 1), repeat=2*d):
            policy = np.array(a).reshape(d, 2)
            changed = np.flatnonzero(np.any(policy != reference, axis=1))
            size = len(changed)
            if not size:
                continue
            diffs = []
            for j in changed:
                options = [i for i in range(d) if i != j]
                diffs.append([z[options[policy[j, int(z[j])]]]
                              - z[options[reference[j, int(z[j])]]] for z in x])
            score = np.mean(-np.log1p(-bet*np.array(diffs)))
            bounds_by_size[size-1] = max(score, bounds_by_size[size-1])
            oracle = max(oracle, np.sum(diffs)/len(x)/d)
            best = max(best, size/d/bet * (1-np.exp(np.log(alpha)/len(x)-score)))
        assert_allclose(np.sort(per_query(g, reference))[::-1].cumsum()/np.arange(1,d+1),
                        bounds_by_size, atol=1e-12)
        assert_allclose(upper_bound(len(x), win, loss, reference, alpha, bet), min(1,best))
        assert_allclose(empirical_opportunity(win, loss), oracle)

    def test_without_replacement(self):
        d, t, bet, alpha = 3, 1, .6, .1
        x = np.repeat(space(d), [2, 1, 1, 2, 1, 0, 1, 6], axis=0)
        reference = np.zeros((d, 2), dtype=int)
        _, win, loss = counts(x, reference, t)
        truth = empirical_opportunity(win, loss)
        vals = []
        for subset in combinations(range(len(x)), 10):
            _, win, loss = counts(x[list(subset)], reference, t)
            vals.append(upper_bound(len(subset), win, loss, reference, alpha, bet))
        self.assertLessEqual(np.mean(np.array(vals) < truth), alpha)

    def test_tables(self):
        rng = np.random.default_rng(682)
        x = rng.integers(0, 2, size=(817, D)).astype(float)
        matrix = x.T @ x / len(x)
        t = 2
        values = context_values(hist(x), t)
        assert_allclose(tables(matrix, raw3(x)), values.reshape(-1, D-t), atol=1e-12)
        policy = pick(values)
        # Direct evaluation on every training profile.
        actual = np.zeros(len(x))
        for s, (pair, choices) in enumerate(zip(*menu(D, t), strict=True)):
            states = 2*x[:, pair[0]] + x[:, pair[1]]
            actual += x[np.arange(len(x)), choices[policy[s, states.astype(int)]]]
        assert_allclose(user_utilities(policy, t) @ hist(x), actual.mean()/len(policy))

    def test_maximum_entropy(self):
        x = space(D)
        third, error = ising(x.T @ x / len(x))
        assert_allclose(third, .125, atol=1e-12)
        self.assertLess(error, 1e-12)


if __name__ == "__main__":
    unittest.main()
