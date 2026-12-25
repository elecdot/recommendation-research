"""Exact checks of the examples in finite.tex and supplementary calculations."""

from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path

import numpy as np
from two_actions import certify, compare_histogram, verify_coefficients

HERE = Path(__file__).resolve().parent


def signed_count(n, squared_mean):
    """Count probabilities with an independent fair orientation, using even powers."""
    probabilities = []
    for i in range(n + 1):
        total = F(0)
        for j in range(i + 1):
            for k in range(n - i + 1):
                if (j + k) % 2 == 0:
                    term = comb(i, j) * comb(n - i, k) * (-1) ** k
                    total += term * squared_mean ** ((j + k) // 2)
        probabilities.append(total * comb(n, i) / 2**n)
    assert sum(probabilities) == 1 and min(probabilities) >= 0
    return probabilities


def count_law(world, t, s):
    result = np.full((t + 1, s + 1), F(0), dtype=object)
    for mass, z, w in world:
        assert mass >= 0 and 0 <= min(z, w) <= max(z, w) <= 1
        result += mass * np.outer(signed_count(t, z), signed_count(s, w))
    assert result.sum() == 1
    return result


def check_worlds(t, s, null, alt, risk):
    assert all(w <= z for mass, z, w in null)
    assert np.array_equal(count_law(null, t, s), count_law(alt, t, s))
    assert sum(mass * w for mass, z, w in alt if z == 0) == risk


def check_hidden_values():
    null = [(F(1), F(1, 2), F(1, 2))]
    alt = [(F(1, 2), F(0), F(1, 2)), (F(1, 2), F(1), F(1, 2))]
    check_worlds(3, 8, null, alt, F(1, 4))
    null = [(F(1, 5), F(1), F(1, 4)), (F(4, 5), F(1, 4), F(1, 4))]
    alt = [(F(9, 25), F(0), F(1, 4)), (F(16, 25), F(5, 8), F(1, 4))]
    check_worlds(5, 18, null, alt, F(9, 100))
    null = [(F(1), F(1, 4), F(1, 4))]
    alt = [(F(1, 4), F(1, 4), F(1)), (F(3, 4), F(1, 4), F(0))]
    assert np.array_equal(count_law(null, 10, 3), count_law(alt, 10, 3))
    assert F(1, 4) * (1 - F(1, 2)) ** 2 == F(1, 16)
    roots = [F(i, 10) for i in [0, 4, 5, 7, 9, 10]]
    zs = [u**2 for u in roots]
    weights = [1 / abs(prod(z - y for y in zs if y != z)) for z in zs]
    normalizer = sum(b / z for b, z in zip(weights[1::2], zs[1::2], strict=True))
    null, alt = [], []
    risk = F(0)
    for i, (z, b) in enumerate(zip(zs, weights, strict=True)):
        if i % 2:
            mass = b / (z * normalizer)
            null.append((mass, z, z))
            alt.append((mass * (1 - z), z, F(0)))
        else:
            mass = b / normalizer
            alt.append((mass, z, F(1)))
            risk += mass * (1 - roots[i]) ** 2
    assert np.array_equal(count_law(null, 9, 3), count_law(alt, 9, 3))
    assert risk == F(534247, 8446684) > F(1, 16)
    print(f"exact hidden risks: 1/4, 9/100, 1/16, {risk}")


def check_scores():
    cases = [
        (8, 2, "0.12929860", "0.16414871"),
        (18, 4, "0.05885952", "0.08054492"),
    ]
    for t, s, threshold, separation in cases:
        score = tuple(map(int, (HERE / f"weights{t}.txt").read_text().split()))
        verify_coefficients(t, s, 32, score)
        exact = certify(score, t, s, 32, 10000, 10**8)
        assert exact["threshold"] == F(threshold)
        assert exact["separation"] <= F(separation)
        if t == 8:
            assert exact["cap"] == F(41722659401723, 441750400000000)
            assert exact["slack"] == 0
        else:
            assert exact["slack"] == F(-340941, 169500800000000)
        for cell in (min(score), max(score)):
            h = tuple(10000 if i == score.index(cell) else 0 for i in range(len(score)))
            mean, reject = compare_histogram(score, h, 10000, 10**8, exact["threshold"])
            assert mean == F(cell, 10**8) and reject == (cell == max(score))
        print(
            f"exact certificate t={t} s={s}: threshold {threshold}, risk <= {separation}"
        )


def check_moment_examples():
    """Numerical checks of spectral lower-bound constructions, no discretized LP."""
    max_err = 0.0
    for d in range(1, 25):
        # Bounded bridges. The nodes are in increasing order.
        r = d + 1
        z = np.sin(np.arange(r + 1) * np.pi / (2 * r)) ** 2
        weights = np.ones_like(z)
        weights[[0, -1]] = 0.5
        weights /= sum(weights[1::2] / z[1::2])
        assert abs(weights[0] - 1 / r**2) < 1e-13
        powers = z[:, None] ** np.arange(d + 1)
        diff = weights[::2] @ powers[::2] - weights[1::2] @ powers[1::2]
        max_err = max(max_err, np.abs(diff).max())
        # Unbounded bridges with a spectral gap. The nodes exclude the added zero.
        for kappa in [0.05, 0.3, 0.7]:
            z = (
                kappa**2
                + (1 - kappa**2) * np.sin(np.arange(d + 1) * np.pi / (2 * d)) ** 2
            )
            diffs = z[:, None] - z[None, :]
            np.fill_diagonal(diffs, 1)
            b = np.prod(-z) / (-z * np.prod(diffs, axis=1))
            assert (b[::2] > 0).all() and (b[1::2] < 0).all()
            b /= b[::2].sum()
            p = 1 / np.cosh(d * np.arctanh(kappa)) ** 2
            target = np.zeros(d + 1)
            target[0] = p
            diff = b @ (z[:, None] ** np.arange(d + 1)) - target
            max_err = max(max_err, np.abs(diff).max())
    assert max_err < 1e-12
    print(f"spectral examples through d=24: greatest moment error {max_err:.3g}")


def check_rank_illustration():
    """A binary proxy, three actions, full rank, all-invalid vs all-valid through T=3.

    With rows specified by (x_i,y_i), choose centered differences (x2-x1,
    x3-x1) and (y2-y1,y3-y1) as two sign vectors in R². The null has
    parallel columns, and the alternative orthogonal columns. Each vector has
    an independent fair sign, and the proxy axis is uniform.
    """

    def worlds(valid):
        for axis, s1, s2 in product(range(2), (-1, 1), (-1, 1)):
            yaxis = axis if valid else 1 - axis
            rows = []
            for i in (-1, 0, 1):
                x = F(s1 * (i == axis), 8)
                y = F(s2 * (i == yaxis), 8)
                # Joint probabilities affine in both margins.
                rows.append(
                    [
                        F(1, 4) + (a * x + b * y) / 2
                        for a, b in product((-1, 1), repeat=2)
                    ]
                )
            yield [value for row in rows for value in row]

    def moments(valid, degree):
        matrix = np.array(list(worlds(valid)), dtype=object)
        out = np.ones((len(matrix), 1), dtype=object)
        for _ in range(degree):
            out = (out[:, :, None] * matrix[:, None, :]).reshape(len(matrix), -1)
        return out.sum(axis=0) / len(matrix)

    assert np.array_equal(moments(True, 3), moments(False, 3))
    assert not np.array_equal(moments(True, 4), moments(False, 4))
    print(
        "full-rank illustration: all 12^3 history probabilities match, degree 4 differs"
    )


if __name__ == "__main__":
    check_hidden_values()
    check_scores()
    check_moment_examples()
    check_rank_illustration()
