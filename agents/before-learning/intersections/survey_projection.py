"""Aggregate certificates for the pre-specified SUSHI A projection audit.

The numerical solver proposes integer completions and dual prices. A
separate rational dual check certifies upper bounds, including when a
proposal solver stops early. No rows, assignments, or counts are saved.
"""

from __future__ import annotations

import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

if not __debug__:
    raise RuntimeError("Exact certificates require Python assertions")

ARCHIVE = Path("artifacts/collaborative-memory/orders/sushi3-2016.zip")
EXPECTED = "4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8"


def menu_a():
    assert sha256(ARCHIVE.read_bytes()).hexdigest() == EXPECTED
    keep = set(np.random.default_rng(461903).permutation(5000)[:2000])
    rows = []
    with (
        ZipFile(ARCHIVE) as archive,
        archive.open("sushi3-2016/sushi3a.5000.10.order") as raw,
    ):
        assert next(raw).split() == [b"10", b"1"]
        for i, line in enumerate(raw):
            if i in keep:
                data = [int(x) for x in line.split()]
                assert data[:2] == [0, 10] and sorted(data[2:]) == list(range(10))
                rows.append(data[2:])
    assert i == 4999 and len(rows) == 2000
    return np.asarray(rows, dtype=np.int64)


def exact_rank(matrix):
    """Rational elimination, using no tolerance or floating point."""
    a = [list(map(Q, map(int, row))) for row in matrix]
    i = 0
    for j in range(len(a[0])):
        for k in range(i, len(a)):
            if a[k][j]:
                a[i], a[k] = a[k], a[i]
                for r in range(i + 1, len(a)):
                    if a[r][j]:
                        t = a[r][j] / a[i][j]
                        a[r] = [x - t * y for x, y in zip(a[r], a[i], strict=True)]
                i += 1
                break
    return i


def walk_test(h):
    a = h.astype(object)
    x = np.ones(len(h), dtype=object)
    vectors = []
    for _ in range(len(h)):
        x = a @ x
        vectors.append(x)
    rank, span = exact_rank(a), exact_rank(vectors)
    assert span <= rank
    return {"gram_rank": rank, "walk_rank": span, "unique_certified": rank == span}


def integer_cap(bound: Q, first_moment: int) -> int:
    """Integral sum |Z-c| has parity sum Z for any integer c and even N."""
    h = int(bound)
    return h - ((h - first_moment) % 2)


def scalar_upper(n, r, s1, s2):
    """Best bound from count, first and second moments of the scalar Z.

    Enumerate all laws on <=3 points matching the moments (extreme
    points). Minimize the maximum of their absolute losses over c. On
    each unit interval this is the upper envelope of affine functions.
    """
    if r == 1:
        return min(s1, n - s1)
    extremal = []
    for a, b, c in combinations(range(r + 1), 3):

        def mass(x, y, z):
            return Q(s2 - (y + z) * s1 + n * y * z, (x - y) * (x - z))

        p, q, w = mass(a, b, c), mass(b, c, a), mass(c, a, b)
        if min(p, q, w) < 0:
            continue
        assert p + q + w == n
        assert a * p + b * q + c * w == s1 and a * a * p + b * b * q + c * c * w == s2
        extremal.append(
            [p * abs(a - d) + q * abs(b - d) + w * abs(c - d) for d in range(r + 1)]
        )
    assert extremal
    best = min(max(f[d] for f in extremal) for d in range(r + 1))
    for d in range(r):
        curves = [(f[d], f[d + 1] - f[d]) for f in extremal]
        for (u, v), (a, b) in combinations(curves, 2):
            if v == b:
                continue
            t = (a - u) / (v - b)
            if 0 < t < 1:
                best = min(best, max(c + t * s for c, s in curves))
    return integer_cap(best, s1)


def row_patterns(m, r):
    a = np.zeros((comb(m, r), m), dtype=np.int64)
    for i, subset in enumerate(combinations(range(m), r)):
        a[i, list(subset)] = 1
    return a


def balanced_score(x, halves):
    """Return the best unnormalized sum of absolute deviations for each half."""
    z = x @ halves.T
    z.sort(axis=0)
    mid = len(x) // 2
    return z[mid:].sum(0) - z[:mid].sum(0)


def constraints(patterns, h):
    m = h.shape[0]
    # Pair counts imply each item count and the total for r >= 2.
    pairs = list(combinations(range(m), 2))
    return (
        np.stack([patterns[:, i] * patterns[:, j] for i, j in pairs]),
        np.array([h[i, j] for i, j in pairs]),
    )


def certified_dual(c, b, costs, n, s1):
    """Solve a continuous relaxation, then establish a rational upper bound."""
    m, d = c.shape
    r1 = len(costs)
    # C^T lambda >= sum_t p_t costs[t], p >= 0, sum_t p_t = 1.
    res = linprog(
        np.r_[b, np.zeros(r1)],
        A_ub=np.c_[-c.T, costs.T],
        b_ub=np.zeros(d),
        A_eq=np.r_[np.zeros(m), np.ones(r1)][None, :],
        b_eq=[1.0],
        bounds=[(None, None)] * m + [(0, None)] * r1,
        method="highs",
    )
    assert res.success
    # Rounding and validation are independent of the solver's tolerances.
    weights = np.maximum(np.rint(10**7 * res.x[m:]), 0).astype(np.int64)
    den = int(sum(weights))
    assert 0 < den <= 2 * 10**7 and np.max(np.abs(res.x[:m])) < 10**4
    coeff = np.rint(den * res.x[:m]).astype(np.int64)
    correction = max(0, int((weights @ costs - coeff @ c).max()))
    assert np.all(coeff @ c + correction >= weights @ costs)
    # No inexact comparison of objective values. Convert to Python ints.
    obj = sum(int(x) * int(y) for x, y in zip(coeff, b, strict=True)) + n * correction
    return integer_cap(Q(obj, den), s1)


def candidate(c, b, costs, limit):
    """Find one integer witness. No optimality claim rests on a solver status."""
    d = c.shape[1]
    result = milp(
        np.r_[np.zeros(d), -1.0],
        integrality=np.r_[np.ones(d), 0],
        bounds=Bounds(np.zeros(d + 1), np.r_[np.full(d, np.inf), limit]),
        constraints=[
            LinearConstraint(np.c_[c, np.zeros(len(b))], b, b),
            LinearConstraint(np.c_[costs, -np.ones(len(costs))], 0, np.inf),
        ],
        options={"node_limit": 300, "mip_rel_gap": 0.0},
    )
    if result.x is None:
        return None
    w = np.rint(result.x[:-1]).astype(np.int64)
    assert (w >= 0).all() and (c @ w == b).all()
    return w


def audit(order, k, halves):
    n, m = order.shape
    original = np.zeros_like(order)
    np.put_along_axis(original, order[:, :k], 1, axis=1)
    gram = original.T @ original
    # Work with the smaller of the selected or excluded sets. Complementing
    # all entries preserves D because the row signs can be reversed.
    x = original if k <= m // 2 else 1 - original
    r = min(k, m - k)
    h = x.T @ x
    observed = balanced_score(x, halves)
    assert np.array_equal(observed, balanced_score(original, halves))
    patterns = row_patterns(m, r)
    c, b = constraints(patterns, h)
    s1 = halves @ h.diagonal()
    s2 = ((halves @ h) * halves).sum(1)
    upper = np.array(
        [scalar_upper(n, r, int(u), int(v)) for u, v in zip(s1, s2, strict=True)]
    )
    assert (upper >= observed).all()
    wide = int(max(upper))
    actual = best = int(max(observed))
    tests = solves = 0
    for j in np.argsort(-upper, kind="stable"):
        if upper[j] <= best:
            continue
        assert r >= 3
        costs = np.abs(np.arange(r + 1).reshape(-1, 1) - patterns @ halves[j])
        u = certified_dual(c, b, costs, n, int(s1[j]))
        tests += 1
        upper[j] = min(u, upper[j])
        assert upper[j] >= observed[j]
        if upper[j] <= best:
            continue
        w = candidate(c, b, costs, int(upper[j]))
        solves += 1
        if w is None:
            continue
        assert w.sum() == n and w.max() <= n
        alt = np.repeat(patterns, w, axis=0)
        if k > m // 2:
            alt = 1 - alt
        assert np.all(alt.sum(1) == k)
        assert np.array_equal(alt.T @ alt, gram)
        scores = balanced_score(alt, halves)
        assert scores[j] == (costs @ w).min()
        assert (upper >= scores).all()
        best = max(best, int(scores.max()))
    certified = int(upper.max())
    assert actual <= best <= certified <= wide
    # Gains in this sample have units 2/(N*M)=1/10,000.
    assert n * m == 20000
    return {
        "k": k,
        **walk_test(gram),
        "observed_bp": actual,
        "scalar_bound_bp": wide,
        "feasible_bp": best,
        "upper_bp": certified,
        "gain_ambiguity_at_least_bp": best - actual,
        "certified_maximum": certified == best,
        "dual_checks": tests,
        "integer_searches": solves,
    }


if __name__ == "__main__":
    data = menu_a()
    cuts = row_patterns(10, 5)
    cuts = cuts[cuts[:, 0] == 1]
    assert len(cuts) == 126
    summary = [audit(data, k, cuts) for k in range(1, 10)]
    print(json.dumps(summary, indent=2))
