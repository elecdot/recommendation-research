"""How much do exact higher-order item counts tell us about a fixed-table split?

Run from the root with PYTHONPATH=agents/before-learning/intersections.
The proposal solvers and rational validators come from the earlier pair study.
Only aggregate statistics leave memory. One objective unit is a basis point.
"""

import json
from collections import Counter

import numpy as np
from survey_game import propose
from survey_minimum import Problem
from survey_projection import (
    balanced_score,
    candidate,
    certified_dual,
    menu_a,
    row_patterns,
)

if not __debug__:
    raise RuntimeError("Exact certificates require Python assertions")

# Exploratory search after e33c509. Both directions are rechecked independently.
MINIMA = {(4, 3): 1427, (5, 3): 1365, (5, 4): 1434, (6, 3): 1492}


class Comparison(Problem):
    def __init__(self, data, k, t):
        n, m = data.shape
        assert (n, m) == (2000, 10)
        a = np.zeros_like(data)
        np.put_along_axis(a, data[:, :k], 1, axis=1)
        self.original_h = a.T @ a
        x = a if k <= 5 else 1 - a
        self.n = n
        self.k = k
        self.r = r = min(k, m - k)
        self.t = t
        self.patterns = p = row_patterns(m, r)
        self.d = len(p)
        self.cuts = row_patterns(m, 5)[:126]
        assert (self.cuts[:, 0] == 1).all()
        self.parity = (self.cuts @ x.sum(0)) % 2
        z = self.cuts @ p.T
        self.costs = np.abs(z[:, None, :] - np.arange(r + 1)[None, :, None])
        self.scores = [balanced_score(a, self.cuts)]
        assert np.array_equal(self.scores[0], balanced_score(x, self.cuts))
        self.observed = int(self.scores[0].max())
        subs = row_patterns(m, t)
        self.c = (subs @ p.T == t).astype(np.int64)
        self.b = (subs @ x.T == t).sum(1)
        self.stats = Counter()
        self.moments = {
            j: (row_patterns(m, j) @ a.T == j).sum(1) for j in range(1, t + 1)
        }
        self.upper = np.array(
            [
                certified_dual(self.c, self.b, row, n, int(s))
                for row, s in zip(self.costs, self.parity, strict=True)
            ]
        )
        self.lower = np.array(
            [
                [self.one_lower(row, self.parity[j]) for row in block]
                for j, block in enumerate(self.costs)
            ]
        )
        assert np.all(self.lower.min(1) <= self.scores[0])
        assert np.all(self.upper >= self.scores[0])

    def check(self, w):
        scores = super().check(w)
        # Recheck every order using the original top k, including for complementary coding.
        patterns = self.patterns if self.k <= 5 else 1 - self.patterns
        for j, b in self.moments.items():
            c = row_patterns(10, j)
            assert np.array_equal((c @ patterns.T == j) @ w, b)
        assert np.all(self.lower.min(1) <= scores)
        assert np.all(self.upper >= scores)
        self.scores.append(scores)
        return scores

    def extrema(self):
        minimum = MINIMA[self.k, self.t]
        assert not self.verify_threshold(minimum - 1, False)
        assert self.verify_threshold(minimum, True)
        assert self.scores[-1].max() == minimum
        maximum = int(max(self.upper))
        for j in np.flatnonzero(self.upper == maximum):
            w = candidate(self.c, self.b, self.costs[j], maximum)
            if w is not None and self.check(w).max() == maximum:
                return minimum, maximum
        raise RuntimeError("Upper endpoint not certified")

    def fixed(self):
        lower = self.lower.min(1)
        safe = int(lower.max())
        for j in np.argsort(-lower, kind="stable"):
            if min(s[j] for s in self.scores) <= safe:
                continue
            for m in np.argsort(self.lower[j]):
                if self.lower[j, m] > safe:
                    break
                ans = propose(self, self.costs[j, m])
                if ans is not None and ans[1][j] <= safe:
                    break
        assert int(np.min(self.scores, axis=0).max()) == safe
        return safe

    def regret(self):
        # Fix the item half, then let the population vary, optimizing users
        # ex post. Bound each competitor's advantage at each possible median.
        upper = np.full(len(self.cuts), 10000, dtype=np.int64)

        def lower():
            scores = np.stack(self.scores)
            return (scores.max(1, keepdims=True) - scores).max(0)

        for j in np.argsort(lower(), kind="stable"):
            if lower()[j] >= min(upper):
                continue
            comparisons = sorted(
                (
                    (int(self.upper[i] - self.lower[j, c]), i, c)
                    for i in range(len(self.cuts))
                    if i != j
                    for c in range(self.r + 1)
                ),
                reverse=True,
            )
            bound = 0
            for gap, i, c in comparisons:
                if lower()[j] >= min(upper):
                    break
                if gap <= max(bound, lower()[j]):
                    break
                costs = self.costs[i] - self.costs[j, c]
                parity = int((self.parity[i] + self.parity[j]) % 2)
                price = certified_dual(self.c, self.b, costs, self.n, parity)
                if price > lower()[j]:
                    w = candidate(self.c, self.b, costs, price)
                    if w is not None:
                        self.check(w)
                bound = max(bound, price)
            if lower()[j] < min(upper):
                upper[j] = max(bound, lower()[j])
        lo, hi = int(lower().min()), int(upper.min())
        assert 0 <= lo <= hi
        return lo, hi

    def solve(self):
        minimum, maximum = self.extrema()
        fixed = self.fixed()
        lo, hi = self.regret()
        return {
            "k": self.k,
            "order": self.t,
            "original_best_bp": self.observed,
            "minimum_bp": minimum,
            "maximum_bp": maximum,
            "minimax_value_error_bp": (maximum - minimum) / 2,
            "fixed_items_guarantee_bp": fixed,
            "minimax_fixed_items_regret_bounds_bp": [lo, hi],
            "original_best_partitions": int(sum(self.scores[0] == self.observed)),
            "best_other_upper_bp": int(max(self.upper[self.scores[0] < self.observed])),
            "witnesses_and_original_checked": len(self.scores),
        }


if __name__ == "__main__":
    rows = menu_a()
    print(json.dumps([Comparison(rows, k, t).solve() for k, t in MINIMA], indent=2))
