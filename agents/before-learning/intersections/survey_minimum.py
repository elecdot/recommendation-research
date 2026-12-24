"""Post-design check of the other endpoint of the SUSHI compatibility set.

Each leaf is either a checked integer completion or an algebraic
certificate that even fractional counts cannot meet the required
constraints after integer parity rounding. Numerical solver status
alone is never taken as a lower bound. All output is aggregate.
"""

from __future__ import annotations

import json
from collections import Counter
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import LinearConstraint, linprog, milp
from survey_projection import balanced_score, constraints, menu_a, row_patterns

# Candidate lower endpoints from exploratory searches. Both the exact
# infeasibility at T-1 and the integer witness at T are checked anew.
GOALS = {3: 1239, 4: 1297, 5: 1281, 6: 1299, 7: 1220}
DEN = 10**7


def integers(x):
    assert np.isfinite(x).all() and np.abs(x).max() < 10000
    return np.rint(DEN * x).astype(np.int64)


class Problem:
    def __init__(self, data, k):
        n, m = data.shape
        original = np.zeros_like(data)
        np.put_along_axis(original, data[:, :k], 1, axis=1)
        self.original_h = original.T @ original
        x = original if k <= 5 else 1 - original
        h = x.T @ x
        self.k = k
        self.n = n
        self.r = min(k, m - k)
        self.patterns = row_patterns(m, self.r)
        self.c, self.b = constraints(self.patterns, h)
        self.cuts = row_patterns(m, 5)
        self.cuts = self.cuts[self.cuts[:, 0] == 1]
        self.parity = (self.cuts @ h.diagonal()) % 2
        z = self.cuts @ self.patterns.T
        self.costs = np.abs(z[:, None, :] - np.arange(self.r + 1)[None, :, None])
        self.d = len(self.patterns)
        self.observed = int(balanced_score(x, self.cuts).max())
        self.stats = Counter()
        self.lower = np.array(
            [
                [self.one_lower(row, self.parity[j]) for row in block]
                for j, block in enumerate(self.costs)
            ]
        )

    def certificate(self, prices, demand):
        """Lower bound on demand @ w under Cw=b, w>=0, sum(w)=n.

        Here prices and demand have an implicit integer denominator.
        """
        gap = max(0, int((prices @ self.c - demand).max()))
        assert np.all(prices @ self.c - gap <= demand)
        return (
            sum(int(i) * int(j) for i, j in zip(prices, self.b, strict=True))
            - gap * self.n
        )

    def one_lower(self, row, parity):
        res = linprog(row, A_eq=self.c, b_eq=self.b, method="highs")
        assert res.success
        bound = Q(self.certificate(integers(res.eqlin.marginals), DEN * row), DEN)
        x = -((-bound.numerator) // bound.denominator)
        return int(x + (x - parity) % 2)

    def check(self, w):
        assert (w >= 0).all() and w.sum() == self.n
        assert np.array_equal(self.c @ w, self.b)
        x = np.repeat(self.patterns, w, axis=0)
        if self.k > 5:
            x = 1 - x
        assert (x.sum(1) == self.k).all()
        assert np.array_equal(x.T @ x, self.original_h)
        scores = balanced_score(x, self.cuts)
        assert np.array_equal(scores, (self.costs @ w).min(axis=1))
        assert np.all(scores % 2 == self.parity)
        return scores

    def verify_threshold(self, target, seek_witness):
        """Return True only after exhibiting an admissible population."""
        rhs = target - (target - self.parity) % 2
        allowed = [list(np.flatnonzero(row <= target)) for row in self.lower]
        if not all(allowed):
            return False
        fixed = [(j, x[0]) for j, x in enumerate(allowed) if len(x) == 1]
        free = [j for j, x in enumerate(allowed) if len(x) > 1]
        assert fixed

        def recurse(selected, left):
            costs = np.stack([self.costs[j, c] for j, c in selected])
            bound = np.array([rhs[j] for j, c in selected])
            res = linprog(
                np.r_[np.zeros(self.d), 1],
                A_ub=np.c_[costs, -np.ones(len(costs))],
                b_ub=bound,
                A_eq=np.c_[self.c, np.zeros(len(self.b))],
                b_eq=self.b,
                bounds=[(0, None)] * self.d + [(None, None)],
                method="highs",
            )
            assert res.success
            # A nonnegative combination of the chosen restrictions must
            # satisfy its aggregate upper bound. Exhibit a strictly larger
            # integer lower bound from the pair prices to close this leaf.
            weights = np.maximum(0, integers(-res.ineqlin.marginals))
            assert sum(weights) <= 2 * DEN
            lower = self.certificate(integers(res.eqlin.marginals), weights @ costs)
            if lower > int(weights @ bound):
                self.stats["dual_leaves"] += 1
                return False
            pred = self.costs @ res.x[:-1]
            violation = pred.min(1) - rhs
            if violation.max() < 1e-6:
                if not seek_witness:
                    raise RuntimeError("Could not certify a lower-bound leaf")
                row = self.costs[np.arange(len(pred)), pred.argmin(1)]
                witness = milp(
                    np.zeros(self.d),
                    integrality=1,
                    constraints=[
                        LinearConstraint(self.c, self.b, self.b),
                        LinearConstraint(row, -np.inf, rhs),
                    ],
                    options={"node_limit": 1000, "mip_rel_gap": 0.0},
                )
                if witness.x is not None:
                    scores = self.check(np.rint(witness.x).astype(np.int64))
                    assert scores.max() <= target
                    self.stats["integer_witness"] += 1
                    return True
                # This cannot certify any negative claim.
                raise RuntimeError("No integer witness for the selected medians")
            j = int(violation.argmax())
            assert j in left
            rest = [i for i in left if i != j]
            self.stats["branches"] += 1
            return any(recurse(selected + [(j, c)], rest) for c in allowed[j])

        return recurse(fixed, free)

    def solve(self):
        t = GOALS[self.k]
        if self.verify_threshold(t - 1, False):
            raise RuntimeError("Lower endpoint contradicted")
        negative = dict(self.stats)
        self.stats.clear()
        if not self.verify_threshold(t, True):
            raise RuntimeError("The candidate endpoint lacks a witness")
        return {
            "k": self.k,
            "observed_bp": self.observed,
            "minimum_bp": t,
            "lower_certificate": negative,
            "witness_search": dict(self.stats),
            "fixed_split_guarantee_at_least_bp": int(self.lower.min(1).max()),
        }


if __name__ == "__main__":
    rows = menu_a()
    print(json.dumps([Problem(rows, k).solve() for k in GOALS], indent=2))
