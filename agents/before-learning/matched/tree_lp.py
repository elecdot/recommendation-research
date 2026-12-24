"""Direct sequence form. No orientation, span, or determinant assumptions."""

from itertools import permutations, product

import numpy as np
from scipy import sparse
from scipy.optimize import linprog


class PolicyTree:
    """Leaf at depth t records t items and t-1 previously supplied responses."""

    def __init__(self, n, symbols, horizon, channels=None):
        self.n = n
        self.symbols = symbols
        self.horizon = horizon
        self.layers = [{}]
        for step in range(1, horizon + 1):
            nodes = {}
            for history in product(range(symbols), repeat=step - 1):
                for p in permutations(range(n), step):
                    nodes[history, p] = len(nodes)
            self.layers.append(nodes)
        self.widths = np.array([len(layer) for layer in self.layers])
        self.start = np.cumsum(self.widths) - self.widths
        self.size = sum(self.widths)
        self.shape = (
            symbols ** (horizon - 1),
            self.widths[-1] // symbols ** (horizon - 1),
        )
        self.channels = [tuple(range(symbols))] if channels is None else channels
        self.flow, self.total = self._consistency()
        self.projection = self._projection()

    def _consistency(self):
        rows, cols, vals = [], [], []
        for j in range(self.n):
            rows.append(0)
            cols.append(self.layers[1][(), (j,)])
            vals.append(1)
        eq = 0
        for t in range(1, self.horizon):
            for (h, p), k in self.layers[t].items():
                for a in range(self.symbols):
                    eq += 1
                    rows.append(eq)
                    cols.append(self.start[t] + k)
                    vals.append(-1)
                    for j in range(self.n):
                        if j not in p:
                            rows.append(eq)
                            cols.append(
                                self.start[t + 1]
                                + self.layers[t + 1][h + (a,), p + (j,)]
                            )
                            vals.append(1)
        matrix = sparse.csr_matrix((vals, (rows, cols)), shape=(eq + 1, self.size))
        return matrix, np.r_[1, np.zeros(eq)]

    def _projection(self):
        # Each row aggregates probabilities for a fixed table and observed word.
        # For fixed x an ordered list has only one feasible sequence of observations.
        rows, cols = [], []
        row_counter = 0
        for table in product(range(self.symbols), repeat=self.n):
            for channel in self.channels:
                codes = {}
                for p in permutations(range(self.n), self.horizon):
                    feedback = tuple(table[j] for j in p)
                    reported = tuple(channel[f] for f in feedback)
                    if reported not in codes:
                        codes[reported] = row_counter
                        row_counter += 1
                    rows.append(codes[reported])
                    cols.append(self.start[-1] + self.layers[-1][feedback[:-1], p])
        return sparse.csr_matrix(
            (np.ones(len(rows)), (rows, cols)), shape=(row_counter, self.size)
        )

    def score(self, x, y, step=None, any_success=False):
        """Only the objective depends on the supplied examples."""
        step = step or self.horizon
        score = np.zeros(self.size)
        for a, b in zip(x, y, strict=True):
            for p in permutations(range(self.n), step):
                history = tuple(a[i] for i in p[:-1])
                column = self.start[step] + self.layers[step][history, p]
                score[column] += max(b[j] for j in p) if any_success else b[p[-1]]
        return score / len(x)

    def sample_policy(self, rng, density=1.0):
        """Generate a behavioral policy, including nonuniform and sparse cases."""
        p = np.zeros(self.size)
        for t in range(1, self.horizon + 1):
            for h, ids in self.layers[t]:
                if t == 1:
                    prev = 1
                else:
                    prev = p[self.start[t - 1] + self.layers[t - 1][h[:-1], ids[:-1]]]
                if ids[-1] == min(set(range(self.n)).difference(ids[:-1])):
                    group = []
                    for j in range(self.n):
                        if j not in ids[:-1]:
                            group.append(
                                self.start[t] + self.layers[t][h, ids[:-1] + (j,)]
                            )
                    positive = rng.random(len(group)) < density
                    if not positive.any():
                        positive[rng.integers(len(group))] = True
                    weights = rng.integers(1, 20, size=len(group)) * positive
                    p[group] = weights * (prev / weights.sum())
        self.validate(p)
        return p

    def from_leaf(self, leaf):
        """Recover the unique realization weights at all prefixes, then verify."""
        assert leaf.shape == self.shape
        p = np.zeros(self.size)
        p[self.start[-1] :] = leaf.ravel()
        for t in range(self.horizon, 1, -1):
            for (h, ids), j in self.layers[t].items():
                if h[-1] == 0:
                    parent = self.layers[t - 1][h[:-1], ids[:-1]]
                    p[self.start[t - 1] + parent] += p[self.start[t] + j]
        self.validate(p)
        return p

    def leaf(self, p):
        return p[self.start[-1] :].reshape(self.shape)

    def validate(self, p, other=None):
        assert np.min(p) >= -1e-8
        np.testing.assert_allclose(self.flow @ p, self.total, rtol=0, atol=1e-8)
        if other is not None:
            assert np.max(np.abs(self.projection @ (p - other))) <= 1e-8

    def best(self, score, base=None):
        if base is None:
            matrix = sparse.vstack(
                [
                    sparse.block_diag([self.flow] * 2),
                    sparse.hstack([self.projection, -self.projection]),
                ],
                format="csr",
            )
            rhs = np.r_[self.total, self.total, np.zeros(self.projection.shape[0])]
            lin = np.r_[-score, score]
        else:
            self.validate(base)
            matrix = sparse.vstack([self.flow, self.projection], format="csr")
            rhs = np.r_[self.total, self.projection @ base]
            lin = -score
        solution = linprog(lin, A_eq=matrix, b_eq=rhs, method="highs")
        if not solution.success:
            raise RuntimeError(solution.message)
        if base is None:
            left, right = np.split(solution.x, 2)
        else:
            left, right = solution.x, base
        self.validate(left, right)
        self.validate(right)
        return score @ (left - right)
