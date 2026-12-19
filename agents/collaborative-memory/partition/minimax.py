"""Worst hit loss after one b=8 release. See minimax.md for the protocol.

Histograms, score differences, choices and LP certificates stay in memory.
Only aggregate values per release are exported.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from math import lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from exact_map import (
    B, compact, local_choices, masks, permutation, score_gaps, scores_and_weights,
    summarize, write,
)


Q = 10**12


def exact_solution(a, b):
    """Solve consistent full-column-rank integer equations over the rationals."""
    n = a.shape[1]
    rows = [list(map(Fraction, row)) for row in np.column_stack((a, b)).tolist()]
    for i in range(n):
        k = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[k] = rows[k], rows[i]
        pivot = [x / rows[i][i] for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [x - row[i] * y for x, y in zip(row, pivot, strict=True)]
        rows[i] = pivot
    assert all(row[-1] == 0 for row in rows[n:])
    return [row[-1] for row in rows[:n]]


def scaled(v):
    denom = lcm(*(x.denominator for x in v))
    assert denom <= Q and all(0 <= x <= 1 for x in v)
    return np.array([int(denom * x) for x in v], dtype=np.int64), denom


def game(grams, sizes):
    origin, changes, _ = local_choices(grams, sizes)
    scores, weights = scores_and_weights(grams.sum(axis=0), sizes.sum(), origin)
    gaps = score_gaps(scores, changes)
    opt, _, possible = masks(gaps)
    free = opt.any(axis=-1)
    # Every rejected i is strictly dominated in every compatible file
    # by one fixed rival j. Merely never being optimal would not suffice.
    survivors = (gaps.swapaxes(-1, -2) <= 0).all(axis=-1)
    assert (survivors[~free].sum(axis=-1) == 2).all()
    assert np.array_equal(survivors[~free], possible[~free])
    start, opts = compact(scores, changes, possible)
    selected = ~free[possible.sum(axis=-1) == 2]
    start, opts = start[selected], opts[:, :, selected]
    opts = opts[opts.any(axis=(1, 2))]
    assert 0 < len(start) <= 11
    return Game(start, opts), weights.sum()


class Game:
    def __init__(self, start, opts):
        self.start, self.opts = start, opts
        self.dim = len(start)
        self.maps = np.array(list(product((0, 1), repeat=self.dim)), dtype=np.int64)
        self.lower = start + opts.min(axis=1).sum(axis=0)
        self.upper = start + opts.max(axis=1).sum(axis=0)
        assert np.all(self.lower < 0) and np.all(self.upper > 0)
        # Bound all signed dot products and sums before scaling by Q.
        bound = int((np.abs(start) + np.abs(opts).max(axis=1).sum(axis=0)).sum())
        assert 4 * Q * bound < 2**63

    def support(self, directions):
        """h(w) = max over compatible files of w times the score gaps."""
        values = directions @ self.start
        gains = directions @ self.opts.reshape(-1, self.dim).T
        return values + gains.reshape(len(values), len(self.opts), -1).max(axis=2).sum(axis=1)

    def worst(self, p, denom=Q):
        """Exact worst loss numerator and a maximizing gap vector for p/denom."""
        assert 0 < denom <= Q and np.all((0 <= p) & (p <= denom))
        directions = self.maps * denom - p
        losses = self.support(directions)
        winner = losses.argmax()
        local = (self.opts @ directions[winner]).argmax(axis=1)
        gaps = self.start + self.opts[np.arange(len(local)), local].sum(axis=0)
        assert losses[winner] == denom * np.maximum(gaps, 0).sum() - gaps @ p
        return int(losses[winner]), gaps

    def deterministic(self):
        """All map differences occur among the 3^dim signed vectors.

        Return the optimum and the best value subject to individually
        minimax actions, allowing favorable choices at local ties.
        """
        m = 3**self.dim
        place = 3 ** np.arange(self.dim, dtype=np.int64)
        mid = m // 2
        table = np.empty(m, dtype=np.int64)
        for i in range(0, m, 2048):
            code = np.arange(i, min(i + 2048, m))
            table[code] = self.support((code[:, None] // place) % 3 - 1)
        index = self.maps @ place
        worst = np.array([table[mid + index - x].max() for x in index])
        lo, hi = -self.lower, self.upper
        individual = ((lo == hi) | (self.maps == (hi > lo))).all(axis=1)
        return int(worst.min()), int(worst[individual].min())

    def certify(self, lp, matrix, intercept):
        """Recover exact strategies from tentative tight rows, then verify."""
        tight = lp.ineqlin.residual < 1e-8
        fixed = np.minimum(lp.x[:-1], 1 - lp.x[:-1]) < 1e-8
        a = np.column_stack((matrix[tight], np.ones(tight.sum(), dtype=np.int64)))
        a = np.vstack((a, np.eye(self.dim, self.dim + 1, dtype=np.int64)[fixed]))
        b = np.r_[intercept[tight], np.rint(lp.x[:-1][fixed]).astype(np.int64)]
        solution = exact_solution(a, b)
        p, denom = scaled(solution[:-1])
        upper = Fraction(self.worst(p, denom)[0], denom)

        mass = -lp.ineqlin.marginals
        keep = mass > 1e-10
        neutral = np.abs(mass @ matrix) < 1e-8
        a = np.vstack((matrix[keep][:, neutral].T, np.ones(keep.sum(), dtype=np.int64)))
        b = np.zeros(len(a), dtype=np.int64)
        b[-1] = 1
        y, denom = scaled(exact_solution(a, b))
        assert y.sum() == denom
        num = int(y @ intercept[keep] - np.maximum(y @ matrix[keep], 0).sum())
        lower = Fraction(num, denom)
        assert lower == upper == solution[-1]
        return lower

    def randomized(self, p):
        """Row generation. Certify both sides by integer arithmetic."""
        _, gaps = self.worst(p)
        rows = [gaps]
        while True:
            matrix = np.array(rows)
            intercept = np.maximum(matrix, 0).sum(axis=1)
            lp = linprog(
                np.r_[np.zeros(self.dim), 1.],
                np.column_stack((-matrix, -np.ones(len(rows)))), -intercept,
                bounds=[(0., 1.)] * self.dim + [(None, None)], method="highs-ds",
                options={"dual_feasibility_tolerance": 1e-9,
                         "primal_feasibility_tolerance": 1e-9},
            )
            assert lp.success, lp.message
            p = np.clip(np.rint(Q * lp.x[:-1]).astype(np.int64), 0, Q)
            y = np.maximum(np.rint(-Q * lp.ineqlin.marginals).astype(np.int64), 0)
            y[y.argmax()] += Q - y.sum()
            assert y.min() >= 0 and y.sum() == Q
            lower = int(y @ intercept - np.maximum(y @ matrix, 0).sum())
            upper, gaps = self.worst(p)
            assert lower <= upper
            if upper - lower <= Q // 10**6:
                value = self.certify(lp, matrix, intercept)
                assert lower <= value * Q <= upper
                return value, lower, upper, len(rows)
            assert not (matrix == gaps).all(axis=1).any(), "duplicate violating file"
            rows.append(gaps)


def evaluate(grams, sizes):
    g, total = game(grams, sizes)
    lo, hi = -g.lower, g.upper
    p = (Q * hi + (lo + hi) // 2) // (lo + hi)
    det, tied = g.deterministic()
    cell_det = int(np.minimum(lo, hi).sum())
    cell_det_shared = g.worst((hi > lo).astype(np.int64), 1)[0]
    local = [Fraction(int(h), int(l + h)) for l, h in zip(lo, hi, strict=True)]
    prob, denom = scaled(local)
    cell_rand = Fraction(int(prob @ lo), denom)
    cell_rand_shared = Fraction(g.worst(prob, denom)[0], denom)
    value, lower, upper, n = g.randomized(p)
    assert value <= det <= tied <= cell_det_shared <= cell_det
    assert value <= cell_rand_shared <= cell_rand
    return dict(
        requests=total, unresolved_cells=g.dim, lp_rows=n,
        deterministic_hits=det, random_hits_num=value.numerator, random_hits_den=value.denominator,
        random_lower_numerator=lower, random_upper_numerator=upper,
        deterministic=det / total, randomized=float(value) / total, gap=(upper - lower) / (Q * total),
        cell_det_bound=cell_det / total, cell_det_shared=cell_det_shared / total,
        cell_det_best_ties=tied / total,
        cell_rand_bound=float(cell_rand) / total, cell_rand_shared=float(cell_rand_shared) / total,
        gain_vs_cell_det=(cell_det_shared - det) / total,
        gain_vs_cell_rand=float(cell_rand_shared - value) / total,
        gain_vs_deterministic=float(det - value) / total,
    )


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    cli.add_argument("--pilot", action="store_true")
    args = cli.parse_args()
    if args.pilot:
        print(evaluate(*permutation(2, 2)))
    else:
        rows = []
        for rep in range(32):
            for volume in (2, 3):
                result = evaluate(*permutation(volume, rep))
                rows.append(dict(volume=volume, nominal=B, rep=rep, **result))
            print("Completed both volumes through replicate", rep, flush=True)
        args.out.mkdir(exist_ok=True, parents=True)
        write(args.out / "minimax.csv", rows)
        skip = {"random_hits_num", "random_hits_den", "random_lower_numerator", "random_upper_numerator"}
        write(args.out / "minimax-summary.csv", [r for r in summarize(rows) if r["field"] not in skip])
