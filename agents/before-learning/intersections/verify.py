"""Synthetic example, exact graph overlap and distortion checks.

No archive or individual data are used. The 12 by 12 instance is a fixed
witness found by searching balanced block switches. The assertions, not
the discovery search, certify the stated finite claim.
"""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb

import numpy as np

if not __debug__:
    raise RuntimeError("Exact certificates require Python assertions")

# A completely synthetic table, with the order of rows and columns fixed.
EXAMPLE = (
    "000111001101",
    "000111101001",
    "000111110010",
    "111000100011",
    "111000001101",
    "111000111000",
    "101101010100",
    "001010010111",
    "100001011110",
    "110011100010",
    "011110110000",
    "010100001111",
)


def binary_pair():
    x = np.array([list(r) for r in EXAMPLE], dtype=np.int32)
    y = x.copy()
    y[:6, :6] = 1 - y[:6, :6]
    return x, y


def small():
    x, y = binary_pair()
    for side in (x, x.T, y, y.T):
        assert np.all(side.sum(1) == 6)
    assert np.array_equal(x.T @ x, y.T @ y)
    assert np.array_equal(x @ x.T, y @ y.T)
    signs = np.array(
        [r for r in product((-1, 1), repeat=12) if sum(r) == 0], dtype=np.int32
    )
    assert len(signs) == comb(12, 6)
    sx = signs @ x @ signs.T
    sy = signs @ y @ signs.T
    assert (sx.max(), sy.max()) == (28, 24)
    both = (sx == 28) & (sy == 24)
    i, j = np.argwhere(both)[0]
    a, b = signs[i], signs[j]
    mask = a[:, None] == b[None, :]
    assert mask.sum() == 72
    assert (x[mask].sum(), y[mask].sum()) == (50, 48)
    assert np.array_equal((2 * x - 1) @ (2 * x - 1).T, (2 * y - 1) @ (2 * y - 1).T)
    # All alternatives under a global sign flip remain equiprobable.
    assert np.array_equal(signs @ (1 - x) @ signs.T, -sx)
    return {
        "policies": int(sx.size),
        "joint_maximizers": int(both.sum()),
        "positive_rows": (np.flatnonzero(a > 0) + 1).tolist(),
        "positive_columns": (np.flatnonzero(b > 0) + 1).tolist(),
        "X_success": "50/72",
        "Y_success": "48/72",
        "X_gain": "28/144",
        "Y_gain": "24/144",
        "X_optima": int((sx == sx.max()).sum()),
        "Y_optima": int((sy == sy.max()).sum()),
    }


def levels():
    for d in range(2, 65):
        masses = [Q(3 * 4 ** (d - 1 - i), 4**d - 1) for i in range(d)]
        assert sum(masses) == 1
        t = masses[0] / 2**d
        for i in range(d):
            assert masses[i] * masses[d - 1 - i] == 4 * t * t
            if i:
                assert masses[i] * masses[d - i] == t * t
        a = sum(masses[i] * masses[d - 1 - i] / 2 for i in range(d))
        b = masses[0] ** 2 / 2**d + sum(masses[i] * masses[d - i] for i in range(1, d))
        assert a == 2 * d * t * t
        assert b == (2**d + d - 1) * t * t
        assert b > a
    return 63


def lift_algebra():
    # Three equal groups. The two terms need only cancel in their sum:
    # e.g. the rotation is NOT a symmetric sign change.
    # These tiny fibers test identities, not the small-norm asymptotic.
    n, q = 3, 4
    a = np.eye(n, dtype=np.int64)
    b = np.roll(a, 1, axis=1)
    left = a + b
    right = a - b
    assert (left @ right.T != 0).any()
    i, u, x, xp = np.indices((n, q, q, q), dtype=np.int64).reshape(4, -1)

    def table(t, w):
        return (
            2 * ((t[:, None] + t[None, :]) % q < q * (1 + w) // 2).astype(np.int64) - 1
        )

    mask = table(u, 0)
    f = table(x, left[i[:, None], i[None, :]])
    g = table(xp, right[i[:, None], i[None, :]])
    z = np.where(mask == 1, f, g)
    w = np.where(mask == 1, f, -g)
    assert np.array_equal(z @ z.T, w @ w.T)
    assert np.array_equal(z.T @ z, w.T @ w)
    for h, k in ((z, a), (w, b)):
        for row in range(n):
            for col in range(n):
                v = h[i == row][:, i == col]
                assert np.all(v.sum(0) == k[row, col] * q**3)
                assert np.all(v.sum(1) == k[row, col] * q**3)
    pair = np.array([[1, -1], [-1, 1]], dtype=np.int64)
    y = (1 + np.kron(z, pair)) // 2
    x = (1 + np.kron(w, pair)) // 2
    assert np.array_equal(x.T @ x, y.T @ y)
    assert np.array_equal(x @ x.T, y @ y.T)
    assert (x.sum(0) == len(i)).all() and (x.sum(1) == len(i)).all()
    # Every three-coordinate marginal is determined by the pair Grams
    # because the complementary copies cancel all odd moments.
    for r in range(0, len(i), 5):
        rows = np.array([r, 2 * r + 1, (3 * r + 2) % (2 * len(i))])
        for a, b in [(x, y), (x.T, y.T)]:
            assert Counter(map(tuple, a[:, rows])) == Counter(map(tuple, b[:, rows]))
    return len(x)


def spectral_group():
    # This checks equality of the two summaries for every sign assignment.
    # Information needed to choose a split is proved in repair.tex.
    sizes = np.arange(4, 8)
    r = len(sizes)
    item = np.array(list(product((-1, 1), repeat=r)), dtype=np.int64)
    group = np.repeat(np.arange(r), 2 * sizes)
    eta = np.tile((-1, 1), len(group) // 2)

    def make(bits):
        return (1 + eta[:, None] * np.array(bits)[group, None] * item[:, group].T) // 2

    init = make(np.ones(r, dtype=np.int64))
    for bits in product((-1, 1), repeat=r):
        x = make(bits)
        assert np.array_equal(x.T @ x, init.T @ init)
        assert np.array_equal(x @ x.T, init @ init.T)
        assert np.array_equal(
            x, init[np.arange(len(group)) ^ (np.array(bits)[group] < 0)]
        )
    return 2**r


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "exact_example": small(),
                "geometric_families": levels(),
                "lift_dimension": lift_algebra(),
                "orientation_tables": spectral_group(),
            },
            indent=2,
        )
    )
