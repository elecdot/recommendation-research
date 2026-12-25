"""Exact and finite-precision checks of the item-omission results.

Uses synthetic row counts only. Run with assertions enabled.
"""

import json
from fractions import Fraction as Q
from itertools import product
from math import comb, floor, pi, sqrt

import numpy as np


def cube(m):
    return np.array(list(product((-1, 1), repeat=m)), dtype=np.int64)


def heads(m):
    z = cube(m)
    return z[z.sum(1) == 0]


def check_marginals(w, v, m):
    a, b = (q.reshape((2,) * m) for q in (w, v))
    for j in range(m):
        assert np.array_equal(a.sum(j), b.sum(j))


def raw_scores(z, w, labels):
    """Raw numerator using M * sum of row weights as denominator."""
    m = z.shape[1]
    assert np.all(w >= 0) and w.sum() % 2 == 0
    rows = z[w > 0]
    weights = w[w > 0]
    out = []
    for start in range(0, len(labels), 128):
        contrasts = (rows @ labels[start : start + 128].T) // 2
        assert contrasts.min() >= -m // 2 and contrasts.max() <= m // 2
        # Deduplicate neither positive nor negative copies at a median.
        order = np.argsort(contrasts, axis=0, kind="stable")
        mass = weights[order]
        below = np.minimum(np.cumsum(mass, axis=0), w.sum() // 2)
        low = np.diff(below, axis=0, prepend=0)
        out.append(
            ((mass - 2 * low) * np.take_along_axis(contrasts, order, axis=0)).sum(0)
        )
    return np.concatenate(out)


def omission(m):
    z = cube(m)
    y = heads(m)
    parity = z.prod(1)
    p = Q(comb(m, m // 2), 2**m)
    a = Q(comb(m - 2, m // 2 - 1), 2 ** (m - 1))
    b = p - a
    v1 = []
    v2 = []
    for e in (1, -1):
        w1 = (parity == e).astype(np.int64)
        # Common denominator 2**(M+2) * (1+2p) for the second comparison.
        w2 = 8 * w1
        single = (z[:, 2:] == -1).all(1) & (z[:, 0] != z[:, 1])
        both = (z[:, 2:] == -1).all(1) & (z[:, 0] == 1) & (z[:, 1] == 1)
        w2[single] += 3 * comb(m, m // 2)
        w2[both] += 2 * comb(m, m // 2)
        assert int(w2.sum()) == 2 ** (m + 2) * (1 + 2 * p)
        v1.append(w1)
        v2.append(w2)
    results = []
    for pair in (v1, v2):
        check_marginals(*pair, m)
        left, right = (raw_scores(z, w, y) for w in pair)
        den = m * int(pair[0].sum())
        if pair is v1:
            assert left.min() == left.max() and right.min() == right.max()
            err = Q(int(abs(left.max() - right.max())), 2 * den)
            assert err == a / m
            results.append(str(err))
        else:
            assert set(left[y[:, 0] == y[:, 1]]) == {left.max()}
            assert set(right[y[:, 0] != y[:, 1]]) == {right.max()}
            assert len(set(left + right)) == 1
            regret = Q(int(left.max() + right.max() - (left + right).max()), 2 * den)
            assert regret == p / (2 * m * (1 + 2 * p))
            assert left.max() - left.min() == right.max() - right.min()
            results.append(str(regret))
    for c in range(-m // 2, m // 2 + 1):
        observed = Q(int(parity @ abs(z @ y[0] // 2 - c)), 2**m)
        val = (
            (-1 if c % 2 == 0 else 1) * Q(comb(m - 2, m // 2 + c - 1), 2 ** (m - 1))
            if abs(c) < m // 2
            else 0
        )
        assert observed == val and -a <= observed <= b
    return {
        "M": m,
        "actions": len(y),
        "value_risk": results[0],
        "item_risk": results[1],
    }


def floor_examples(m):
    z = cube(m)
    parity = z.prod(1)
    actions = heads(m)
    u = np.array([1, 1, -1, -1] * (m // 4))
    v = np.array([1, -1, 1, -1] * (m // 4))
    x2 = (z @ u) ** 2
    y2 = (z @ v) ** 2
    assert u @ v == 0
    rho = Q(comb(m - 2, m // 2 - 1), 2 ** (m - 2))
    gaps = []
    for a in (1, 2):
        counts = [m + a * x2 + y2 + e * parity * (x2 - y2) for e in (1, -1)]
        den = m * int(counts[0].sum())
        assert den == m * m * 2**m * (a + 2)
        assert all(np.array_equal(w, w[::-1]) for w in counts)
        sizes = (z.sum(1) + m) // 2
        for k in range(m + 1):
            assert (counts[0] - counts[1])[sizes == k].sum() == 0
        for i in range(m):
            full = (counts[0] - counts[1]).reshape((2,) * m)
            omit = full.sum(axis=i).ravel()
            arows = cube(m - 1)
            preds = 8 * arows.prod(1) * (arows @ np.delete(u[i] * u - v[i] * v, i))
            assert np.array_equal(omit, preds)
        left, right = (raw_scores(z, w, actions) for w in counts)
        for e, result in ((1, left), (-1, right)):
            formula = (a * (m - 3) + e) * (actions @ u) ** 2 + ((m - 3) - e) * (
                actions @ v
            ) ** 2
            changes = [Q(int(r - result[0]), den) for r in result]
            expected = [
                rho * int(g - formula[0]) / (2 * m * m * (a + 2) * (m - 3))
                for g in formula
            ]
            assert changes == expected
        if a == 1:
            assert left.max() == right.max()
            regret = Q(int(left.max() + right.max() - (left + right).max()), 2 * den)
            assert regret == rho / (6 * (m - 3))
            gaps.append(str(regret))
        else:
            assert np.array_equal(left == left.max(), right == right.max())
            assert int((left == left.max()).sum()) == 2
            gap = Q(int(left.max() - right.max()), den)
            assert gap == rho / (4 * (m - 3))
            gaps.append(str(gap))
    return {"M": m, "actions": len(actions), "regret": gaps[0], "value_gap": gaps[1]}


def check_signs(m):
    """Compute the integrated sign-mask kernel via binomial expansion."""
    n = m - 1
    b = [Q(comb(n, i), 2**n) for i in range(m)]
    p = [Q(comb(m, i), 2**m) for i in range(m + 1)]
    c = [sum(p[: i + 1]) for i in range(m)]
    factor = []
    for k in range(n + 1):
        # Mask with exactly k fixed negative signs at specified positions.
        factor.append(
            sum(
                Q((-1) ** i * comb(k, i) * comb(n - k, j), 2**n * (1 + i + j))
                for i in range(k + 1)
                for j in range(n - k + 1)
            )
        )
    g = []
    for l in range(n + 1):
        row = [Q(0)] * m
        for u in range(l + 1):
            for v in range(n - l + 1):
                row[l - u + v] += comb(l, u) * comb(n - l, v) * factor[u + v]
        assert sum(row) == 1
        for j, a in enumerate(row):
            assert b[l] * a == Q(4, m) * c[min(l, j)] * (1 - c[max(l, j)])
        g.append(row)
    jm = floor(m / 2 - sqrt(m))
    jp = floor(m / 2 + sqrt(m))
    mass = []
    for h in range(m + 1):
        coef = [2 * p[h] * (int(l >= h) - c[l]) / b[l] for l in range(m)]
        scale = m * p[h] / (2 * (c[jp] - c[jm]))
        remainder = [coef[l] - scale * (g[l][jp] - g[l][jm]) for l in range(m)]
        assert not any(remainder[: min(h, jm)])
        assert not any(remainder[max(h, jp + 1) :])
        mass.append(abs(scale) + sum(map(abs, remainder)))
        for k in range(m + 1):
            # Every point mass, including the two endpoints.
            r = [Q((m - k) * int(l == k) + k * int(l == k - 1), m) for l in range(m)]
            shifted = [(-1) ** l * w for l, w in enumerate(r)]
            val = (
                sum(w * d for w, d in zip(shifted, coef, strict=True))
                + (-1) ** k * p[h]
            )
            assert val == (-1) ** h * int(h == k)
            dev = sum(r[l] * abs(Q(l, n) - Q(h, m)) for l in range(m))
            assert dev == Q(abs(k - h), m) + int(k == h) * Q(2 * h * (m - h), m * m * n)
    assert max(mass) ** 2 < 16 * m
    return {
        "M": m,
        "green_entries": m * m,
        "point_mass_checks": (m + 1) ** 2,
        "max_weight_squared_below_16M": True,
    }


def grid_checks():
    # Test finite Toeplitz sections independently, including the two tails.
    tests = 0
    nodes, weights = np.polynomial.legendre.leggauss(48)
    for m in (4, 8, 16, 32, 64):
        n = m - 1
        counts = np.arange(m)
        prob = (counts**2 + 1) / (counts**2 + 1).sum()
        for scale in (0.5, 1.0, 2.0, 4.0, 8.0):

            def soft(x, t=scale):
                return np.logaddexp(t * x, -t * x) / t

            k = counts[:, None] - counts[None, :]
            p = (soft(k + 1) + soft(k - 1) - 2 * soft(k)) / 2
            eig = np.linalg.eigvalsh(p).min()
            w = pi * pi / (2 * scale)
            assert eig >= 4 / pi**2 * w / np.sinh(w) - 1e-12
            deriv = np.zeros_like(p)
            for node, weight in zip(nodes, weights, strict=True):
                s = (1 + node) / 2
                deriv += (
                    weight * (np.tanh(scale * (k + s)) - np.tanh(scale * (k - s))) / 4
                )
            assert np.abs(deriv - p).max() < 1e-12
            dist = abs(k) @ prob / m
            observed = soft(k) @ prob / m
            # Convolution at interior l with atoms outside 1..n-1.
            # Left sum of p_r for r>=l telescopes once, and its first
            # excess moment is (soft(l)-l)/2. Similar for the right tail.
            tail = np.zeros(m)
            for side, edge in ((counts, 0), (n - counts, n)):
                a = (1 - soft(side) + soft(side - 1)) / 2
                tail += a * dist[edge] + (soft(side) - side) / (2 * m)
            recovered = np.linalg.solve(p[1:n, 1:n], (observed - tail)[1:n])
            assert abs(recovered - dist[1:n]).max() < 1e-9
            assert abs(np.linalg.solve(p, deriv @ prob) - prob).max() < 1e-9
            tests += 1
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    print(
        json.dumps(
            {
                "omission": [omission(m) for m in range(4, 13, 2)],
                "varying_sizes": [floor_examples(m) for m in (8, 12)],
                "integrated_masks": [
                    check_signs(m) for m in (6, 8, 10, 16, 20, 24, 32)
                ],
                "numerical_grid_cases": grid_checks(),
            },
            indent=2,
        )
    )
