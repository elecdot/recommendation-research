"""Finite checks of the monotone extensions in orientation.tex and endpoint.tex."""

from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor, isqrt, log2

import numpy as np
from numpy.polynomial import Chebyshev, Polynomial
from scipy.special import betainc


def exact_error(x, y):
    """Eliminate the intercept at fixed slope, then minimize an affine envelope."""
    lines = [(F(0), F(0))]
    for a, b in zip(x, y, strict=True):
        lines.extend([(a, -b), (1 - a, b - 1)])
    for i, j in [(0, 1), (1, 0)]:
        lines.append(((x[j] - x[i]) / 2, (y[i] - y[j]) / 2))
    slopes = {F(0), F(1)}
    for (a, b), (c, d) in combinations(lines, 2):
        if a != c:
            t = (d - b) / (a - c)
            if 0 < t < 1:
                slopes.add(t)
    return min(max(a * slope + b for a, b in lines) for slope in slopes)


def check_endpoints():
    grid = [F(i, 4) for i in range(5)]
    for a, b, c, d in product(grid, repeat=4):
        optimum = exact_error((a, b), (c, d))
        p, u, q, x = (a + b) / 2, (a - b) / 2, (c + d) / 2, (c - d) / 2
        for _ in range(2):
            determinant = p * x - q * u
            assert optimum > 0 or x * determinant <= 0
            if q <= p:
                error = min(abs(x), abs(determinant) / p) if x * determinant > 0 else 0
                assert optimum == error, (a, b, c, d, error, optimum)
            p, q, u, x = 1 - p, 1 - q, -u, -x
    print(
        f"both branches agree with the independent exact fit on {len(grid) ** 4} pairs"
    )


def check_windows():
    # Cover exact dyadic boundaries and points on either side.
    z = np.unique(np.r_[np.exp2(np.linspace(-28, 0, 4001)), np.exp2(-np.arange(29.0))])
    total = 0
    for r in [1, 2, 3, 5, 8, 17, 32, 65, 127, 512]:
        cover = np.zeros_like(z)
        null = np.zeros_like(z)
        for j in range(floor(2 * log2(r)) + 1):
            chi = 2.0 ** (-j)
            d = isqrt(r * r // 2**j)
            l = max(1, isqrt(2**j) // 2)
            v = z / chi
            ratio = np.sin(l * np.arcsin(np.sqrt(z))) / (l * np.sqrt(z))
            f = np.clip(ratio**2, 0, 1)
            window = v * betainc(8 * d, 8 * d + 1, f)
            assert np.all(f <= np.minimum(1, 16 / v) + 1e-12)
            assert np.all(f[v <= 1] >= 8 / np.pi**2 - 1e-12)
            active = (v >= 0.5) & (v <= 1)
            assert np.all(window[active] >= 0.25 - 1e-12)
            cover[active] += window[active]
            # Maximum Chebyshev-square factor for any null product in [-R²,0].
            log_arg = np.arccosh(np.maximum(1, (v / 256) ** 2 - 1))
            log_factor = 2 * (np.logaddexp(d * log_arg, -d * log_arg) - np.log(2))
            positive = window > 0
            null[positive] += np.exp(np.log(window[positive]) + log_factor[positive])
            total += len(z)
        assert np.all(cover[z >= 1 / r**2] >= 0.25 - 1e-12)
        assert null.max() <= 513
    print(f"endpoint windows: {total} point/scale checks")


def sign_polynomial(k):
    assert k % 2
    numerator = Chebyshev.basis(k).convert(kind=Polynomial)
    assert numerator.coef[0] == 0
    quotient = Polynomial(numerator.coef[1:])
    return (quotient * quotient).integ() / (2 * k)


def check_bivariate_matching():
    max_diff = 0
    pairs = [(7, 7), (5, 10), (3, 18), (4, 31), (12, 13), (20, 32)]
    for r, n in pairs:
        # Choose N with log cap at least n, and t=r, s=n, so a_s=a_t.
        a, b = 1 / (32 * 40), 1 / 32
        assert b <= a * r * n
        k = ceil(n / r)
        k += 1 - k % 2
        delta = 1e-4 * np.sqrt(a * b / (r * n))
        left, right = delta / a, 20 * delta / (b * k)
        mu, g = (right - left) / 2, (right + left) / 2
        d = 4 * n
        idx = np.arange(d + 1)
        z = g**2 + (0.25 - g**2) * np.sin(idx * np.pi / (2 * d)) ** 2
        signed_weights = (-1.0) ** idx / (z - mu**2)
        signed_weights[[0, -1]] /= 2
        signed_weights /= signed_weights.sum()
        assert 1 / signed_weights[::2].sum() >= 0.99
        theta = np.r_[mu + np.sqrt(z), mu - np.sqrt(z)]
        prob = (1 - mu / np.sqrt(z)) / 2
        weights = np.r_[prob * signed_weights, (1 - prob) * signed_weights]
        u = sign_polynomial(k)(theta)
        v = delta / a + theta
        slope = a * v / (b * u)
        assert slope.min() >= -1e-10 and slope.max() <= 1 + 1e-10
        assert np.max(np.abs(u)) <= 1 and np.max(np.abs(v)) <= 1
        joint = (u[:, None] ** np.arange(r + 1)).T @ (
            weights[:, None] * v[:, None] ** np.arange(n + 1)
        )
        target = np.zeros_like(joint)
        target[0] = (delta / a) ** np.arange(n + 1)
        max_diff = max(max_diff, np.max(np.abs(joint - target)))
    assert max_diff < 1e-11
    print(
        f"mixed lower bound: {len(pairs)} rectangles, greatest moment error {max_diff:.3g}"
    )


if __name__ == "__main__":
    check_endpoints()
    check_windows()
    check_bivariate_matching()
