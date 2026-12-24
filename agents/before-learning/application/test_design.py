"""Checks using synthetic responses and the isolated Mixmosa development component."""

import unittest
from functools import cache
from itertools import combinations, permutations, product

import numpy as np
from scipy.optimize import linprog

import bilateral
import cards
import design
import evaluate
import exact
import learn
import run_cards


def direct_free(cost):
    """Solve on individual arcs without collapsing repeated feature types."""
    i, j, boundary = design.graph(len(cost))
    result = linprog(
        np.r_[-cost[i, j], cost[i, j]],
        A_ub=np.ones((1, 2 * len(i))),
        b_ub=[2],
        A_eq=np.c_[boundary, -boundary],
        b_eq=np.zeros(len(cost)),
        method="highs",
    )
    assert result.success
    return -result.fun


def delta(p, q, w):
    c = (p[1] - q[1]) - (p[0] - q[0])
    return 0.5 * (w * c).sum()


def independent_scores(a, z, p):
    n = len(a)
    values = np.zeros(4)
    for x in product((0, 1), repeat=n):
        px = np.prod(np.where(x, a, 1 - a))
        for r in product((0, 1), repeat=n):
            mass = px * np.prod(np.where(r, z, 1 - z))
            for i, j in permutations(range(n), 2):
                y = x[i] * r[i]
                v = x[j] * r[j]
                values += (
                    mass
                    * p[x[i], i, j]
                    * np.array([y or v, v, x[i] + x[j], x[i] or x[j]])
                )
    return values


def features(choices):
    return tuple(design.Features(5, a, r) for a, r in choices)


class Design(unittest.TestCase):
    def test_bilateral_against_unrestricted_query_tree(self):
        rng = np.random.default_rng(240011)
        for n in range(2, 6):
            for _ in range(12):
                probs = rng.integers(1, 9, size=(2, n)) / 9

                @cache
                def best(state, n=n, probs=probs):
                    if any(state[i] == state[i + n] == 1 for i in range(n)):
                        return 1.0
                    values = [0.0]
                    for ix, item in enumerate(state):
                        a = ix // n
                        if item >= 0 or state[a * n : a * n + n].count(-1) <= n - 2:
                            continue
                        no, yes = (
                            best(state[:ix] + (v,) + state[ix + 1 :]) for v in (0, 1)
                        )
                        p = probs[a, ix % n]
                        values.append(p * yes + (1 - p) * no)
                    return max(values)

                x, z = rng.integers(0, 2, size=(2, n))
                expected, actual = bilateral.optimum(*probs, x, z)
                self.assertAlmostEqual(expected, best((-1,) * (2 * n)), places=10)
                self.assertAlmostEqual(
                    actual, bilateral.optimum(*probs[::-1], z, x)[1], places=10
                )
        for probs in (
            np.array([[0.35, 0.42, 0.63], [0.65, 0.30, 0.58]]),
            np.full((2, 3), 0.5),
        ):
            achieved = 0.0
            for bits in product((0, 1), repeat=6):
                vals = np.array(bits).reshape(2, 3)
                best_score, actual = bilateral.optimum(*probs, *vals)
                achieved += actual * np.prod(np.where(vals, probs, 1 - probs))
            self.assertAlmostEqual(achieved, best_score, places=11)

    def setUp(self):
        self.fits = run_cards.fit_models()
        self.sample = features([(4, 1), (2, 2), (2, 2), (1, 4)])

    def test_bernoulli_scoring(self):
        a, z = design.rates(self.sample)
        policies, _ = evaluate.policies(self.sample, self.fits)
        for policy in policies.values():
            observed = independent_scores(a, z, policy)
            np.testing.assert_allclose(
                design.payoffs(policy, a, z), observed, atol=1e-11, rtol=0
            )

    def test_all_feedback_words(self):
        for f in (
            self.sample,
            features([(2, 3), (3, 4)]),
            features([(1, 3), (2, 2), (4, 5), (0, 5), (5, 4)]),
        ):
            plans, _ = evaluate.policies(f, self.fits)
            for word in product((0, 1), repeat=len(f)):
                # Enumerate paths directly, without calling evaluate.report_law.
                for comparison, (left, right) in evaluate.PAIRS.items():
                    if comparison in ("direct", "first_fixed", "given", "accept"):
                        continue
                    gaps = np.zeros((2, 2))
                    c = plans[left] - plans[right]
                    for i, j in permutations(range(len(f)), 2):
                        gaps[word[i], word[j]] += c[word[i], i, j]
                    np.testing.assert_allclose(gaps, 0, rtol=0, atol=1e-12)

    def test_mask(self):
        event = cards.load_development()[0]
        u = next(iter(event))
        old = design.problem(event, u)
        original = event[u].copy()
        for j, (x, z) in original.items():
            event[u][j] = (1 - x, 1 - z)
            event[j][u] = (1 - z, 1 - x)
        self.assertEqual(old, design.problem(event, u))

    def test_permutation_equivariance(self):
        p, _ = evaluate.policies(self.sample, self.fits)
        for order in permutations(range(4)):
            q, _ = evaluate.policies(tuple(self.sample[i] for i in order), self.fits)
            for key in p:
                np.testing.assert_allclose(
                    p[key][:, order, :][:, :, order], q[key], rtol=0, atol=1e-12
                )

    def test_independent_optimization(self):
        rng = np.random.default_rng(20261225)
        for n in range(2, 12):
            for _ in range(10):
                f = features(rng.integers(6, size=(n, 2)).tolist())
                a, r = design.rates(f)
                joint = a * r
                w = np.outer(a, joint) - np.outer(joint, a)
                tests = [(None, w)]
                for label in ("projected", "raw"):
                    score = learn.scorer(self.fits[label])
                    tests.append((score, np.array(score(f)) / 10**8))
                for scorer, cost in tests:
                    cycle = design.feature_cycle(f, score_matrix=scorer)
                    plus, minus = design.oriented_pair(f, cycle)
                    self.assertAlmostEqual(
                        delta(plus, minus, cost), direct_free(cost), places=7
                    )
                    for label, weights in (
                        ("uniform", np.ones(n)),
                        ("interest", a),
                        ("product", joint),
                        ("strong", joint**2),
                    ):
                        base, alt = exact.policies(f, label, scorer)
                        raw = design.sequential(weights)
                        np.testing.assert_allclose(base[0], raw, atol=1e-12, rtol=0)
                        # Use unique artificial features to solve on the uncollapsed graph.
                        other = design.exact_match(tuple(range(n)), raw, cost)
                        self.assertAlmostEqual(
                            delta(alt, base, cost), delta(other, base, cost), places=7
                        )
                        design.validate(alt, base[0])
                best = design.feature_cycle(f, 3)
                one, two = design.oriented_pair(f, best)
                wanted = max(
                    [0.0]
                    + [
                        2 * abs(w[i, j] + w[j, k] + w[k, i]) / 3
                        for i, j, k in combinations(range(n), 3)
                    ]
                )
                self.assertAlmostEqual(delta(one, two, w), wanted, places=10)

    def test_sign_size(self):
        self.assertEqual(evaluate.tail(3, 3), 1 / 8)
        for n in range(2, 6):
            grid = np.arange(5) / 4
            for j in range(n // 2 + 1, n + 1):
                bound = float(evaluate.tail(j, n))
                for probs in product(grid, repeat=n):
                    if sum(probs) > n / 2:
                        continue
                    p = np.array([1.0])
                    for v in probs:
                        p = np.convolve(p, [1 - v, v])
                    self.assertLessEqual(sum(p[j:]), bound + 1e-14)


if __name__ == "__main__":
    unittest.main()
