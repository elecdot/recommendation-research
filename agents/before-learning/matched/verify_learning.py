"""Checks for the original learning constructions (a82f5e0).

The current proof strengthens the joint-law construction and centers the
estimator. See verify_spectrum.py, verify_coverage.py and referee-learning.md.
"""

import json
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial

import numpy as np
from scipy.optimize import linprog

from flow import best_replacement, objective, spaces


def check_equal(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=0)


def sparse_check(m):
    n = m + 2
    s = spaces(n, m)
    x = np.array(list(product(range(m), repeat=n)))
    y = 0.5 * (x == 1)
    # Independently generate signs by evaluating a centered indicator determinant.
    centered = np.vstack([-np.ones(m - 1), np.eye(m - 1)])
    bias = np.rint(np.linalg.det(centered[x[:, : m - 1]])).astype(int)
    target = m - 1
    y[:, target] += 0.25 * bias * (x[:, target] == 1)
    w = objective(s, x, y)
    assert np.all((y >= 0) & (y <= 1))
    check_equal(w[0], 0.25 * factorial(m - 1) / m**m)
    check_equal(w[1:], 0)
    # Mean conditional outcome given any strictly smaller set of observations.
    for group in combinations(range(n), m - 1):
        residual = Counter()
        for row, shift in zip(x, bias * (x[:, target] == 1), strict=True):
            if target in group:
                residual[tuple(row[i] for i in group)] += int(shift)
        assert not any(residual.values())
    # Average the random-order statistic on every face, without flow.py signs.
    for f, items in enumerate(s.faces):
        mean = 0.0
        for order in permutations(range(m)):
            p = [items[i] for i in order]
            perm = np.linalg.det(np.eye(m)[list(order)])
            hit = (x[:, p[:-1]] == np.arange(1, m)).all(axis=1)
            mean += perm * (y[:, p[-1]] * hit).mean()
        check_equal(mean, w[f])
    return {"m": m, "tables": len(x), "faces": len(w), "signal": round(w[0], 10)}


def groups(m, l):
    """One pair of copies per probe block. Two terminal pairs."""
    p = m - 1
    signs = np.array(list(product((-1, 1), repeat=p * l))).reshape((-1, p, l))
    choices = np.array(list(product(range(l), repeat=p)))
    monomial = signs[:, np.arange(p), choices].prod(axis=-1)
    x = []
    for k, group in enumerate(signs.transpose(1, 2, 0), start=1):
        for vector in group:
            for orientation in (1, -1):
                x.append(k * (vector == orientation))
    a = len(x)
    x.extend([np.ones(len(signs), dtype=int)] * 4)
    return np.stack(x, axis=1), a, signs, monomial, choices


def dense_check(m, l, rng):
    p = m - 1
    x, a, signs, monomial, subsets = groups(m, l)
    n = x.shape[1]
    s = spaces(n, m)
    # Choose a bounded function in each required direction using a finite LP.
    tilt = 0.25 * 3 ** (-p / 2) / (l ** (p / 2))
    theta = rng.choice([-1, 1], size=(2, len(subsets)))
    y = np.zeros_like(x, dtype=float)
    for j, target in enumerate(theta):
        # Mod out whole-group signs to enforce oddness, fixing S[k,0]=1.
        representatives = (signs[:, :, 0] == 1).all(axis=1)
        reduced = monomial[representatives]
        answer = linprog(
            np.zeros(len(reduced)),
            A_eq=reduced.T / len(reduced),
            b_eq=tilt * target,
            bounds=(-0.25, 0.25),
            method="highs",
        )
        assert answer.success
        lookup = {
            tuple(row.flat): f
            for row, f in zip(signs[representatives], answer.x, strict=True)
        }
        bias = np.array(
            [lookup[tuple((row * row[:, :1]).flat)] * row[:, 0].prod() for row in signs]
        )
        check_equal(monomial.T @ bias / len(x), tilt * target)
        for k in range(p):
            other = np.delete(signs, k, axis=1).reshape(len(x), -1)
            sums = Counter()
            for row, b in zip(other, bias, strict=True):
                sums[tuple(row)] += b
            check_equal(list(sums.values()), 0)
        y[:, a + 2 * j] = 0.5 + bias
        y[:, a + 2 * j + 1] = 0.5 - bias
    # Determinants are linear in y, so integrate over the terminal bit exactly.
    w = objective(s, x, y)
    w0 = objective(s, x, np.broadcast_to((np.arange(n) >= a) * 0.5, x.shape))
    predicted = np.zeros(len(w))
    for k, face in enumerate(s.faces):
        if [i // (2 * l) for i in face[:-1]] == list(range(p)) and face[-1] >= a:
            j = (face[-1] - a) // 2
            h = tuple(i // 2 % l for i in face[:-1])
            idx = np.ravel_multi_index(h, (l,) * p)
            predicted[k] = theta[j, idx] * (-1) ** (sum(face) % 2)
    check_equal(w - w0, predicted * (2 ** (-p) * tilt))
    check_equal(s.boundary @ predicted, 0)
    check_equal(w0 @ predicted, 0)
    assert np.count_nonzero(predicted) == 4 * (2 * l) ** p
    base = np.full((len(s.words), len(s.paths)), 1 / len(s.paths))
    gain, _ = best_replacement(s, w, base)
    check_equal(gain, np.abs(w - w0).mean())
    return {
        "m": m,
        "blocks": l,
        "sign_vectors": len(x),
        "faces": len(w),
        "informative": int(np.count_nonzero(predicted)),
        "gain": round(gain, 10),
    }


def short_banks(m):
    """Signed counts for the two laws with shared terminal bit."""
    x, a, _, monomial, _ = groups(m, 1)
    n = x.shape[1]
    y = np.zeros_like(x)
    y[:, a::2] = 1
    cards_1 = 2 * x + y
    y[:, a:] = 1 - y[:, a:]
    cards_0 = 2 * x + y
    banks = 0
    for fields in combinations(range(n), m - 1):
        counts = Counter()
        for u, delta in enumerate(monomial[:, 0]):
            counts[tuple(cards_1[u, fields])] += int(delta)
            counts[tuple(cards_0[u, fields])] -= int(delta)
        assert not any(counts.values())
        banks += 1
    return banks


if __name__ == "__main__":
    rng = np.random.default_rng(25122027)
    results = {
        "seed": 25122027,
        "sparse": [sparse_check(m) for m in range(2, 5)],
        "dense": [dense_check(m, l, rng) for m, l in [(2, 3), (3, 2), (4, 1)]],
        "short_banks": [short_banks(m) for m in range(2, 6)],
    }
    print(json.dumps(results, indent=2))
