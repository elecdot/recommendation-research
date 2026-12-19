"""Checks for pointwise.tex. No input files, random draws, or third-party packages.

Run from this directory with
uv run --locked --offline --no-cache --no-sync python check_pointwise.py

The twelve-market-type example uses exact fractions. The clipping check sums
the ternary distribution by integer convolution, then evaluates the analytic
inequality with 50-digit decimals. It is a grid check, not a coverage simulation.
"""

from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product


def check_twelve():
    n, t, s, shift = 145, Q(1, 4), Q(3, 8), Q(1, 8)
    assert shift**2 * (n - 1) == 6 * s
    assert 0 < shift < t < s and t + s < 1
    rows = list(product((-1, 1), repeat=3))
    psi = [(x, y, z, y * z, x * z, x * y) for x, y, z in rows]
    chi = [x * y * z for x, y, z in rows]
    features = list(zip(*psi, strict=True))
    for row, parity in zip(psi, chi, strict=True):
        for sign in (-1, 1):
            assert (row[0] + sign * row[3]) ** 2 == 2 * (1 + sign * parity)

    def average_profile(u):
        return tuple((1 + u * parity) / 8 for parity in chi)

    def mean(p, f):
        return sum(w * val for w, val in zip(p, f, strict=True))

    def second(p, i, j):
        return mean(p, [row[i] * row[j] for row in psi])

    center = average_profile(t)
    laws = []
    for j, sign in product(range(6), (-1, 1)):
        p = tuple(
            w + sign * shift * f / 8
            for w, f in zip(center, features[j], strict=True)
        )
        assert sum(p) == 1 and min(p) > 0 and mean(p, chi) == t
        assert all(
            mean(p, f) == sign * shift * (i == j) for i, f in enumerate(features)
        )
        laws.append(p)
    assert len(set(laws)) == 12
    assert tuple(sum(col) / 12 for col in zip(*laws, strict=True)) == center
    assert all(mean(center, f) == 0 for f in features)

    # Compute the summary directly, before using the proposed formula.
    for i, j in product(range(6), repeat=2):
        summary = sum(
            second(p, i, j)
            + (n - 1) * mean(p, features[i]) * mean(p, features[j])
            for p in laws
        ) / 12
        opposite = (i - j) % 6 == 3
        assert summary == (1 + s) * (i == j) + t * opposite
        for u in (t, (t - s) / 2):
            residual = summary - second(average_profile(u), i, j)
            assert residual == s * (i == j) + (t - u) * opposite
            assert s - abs(t - u) > 0  # smaller eigenvalue of each 2 by 2 block

    # No claim that the other table law of the asymptotic lemma exists at n=145.
    # The twelve-point law itself has a positive sign certificate at this n.
    caps = []
    for i, mass in enumerate(center):
        prob = sum(p[i] ** n for p in laws) / 12
        cap = mass + shift / 8
        assert mass**n <= prob <= cap**n
        caps.append(cap)
    lower = 1 - 2 * sum(cap for cap, c in zip(caps, chi, strict=True) if c < 0)
    upper = 2 * sum(cap for cap, c in zip(caps, chi, strict=True) if c > 0) - 1
    assert (lower, upper) == (t - shift, t + shift) and lower > 0
    regret = t * (1 - t / s) / 2
    assert regret == Q(1, 24)
    print(
        f"exact n={n} types={len(laws)} t={t} s={s} sign_interval=[{lower},{upper}] "
        f"original_limiting_regret={regret}"
    )


def ternary_sum(n, counts):
    """Integer numerators for sum values -n through n, with denominator 8**n."""
    weights = [1]
    for _ in range(n):
        new = [0] * (len(weights) + 2)
        for i, weight in enumerate(weights):
            for j, count in enumerate(counts):
                new[i + j] += weight * count
        weights = new
    assert sum(weights) == 8**n
    return weights


def check_clipping():
    sizes = (1, 2, 3, 5, 8, 12, 16, 32)
    scales = tuple(map(D, ("0.05", "0.3", "0.9", "1.5", "2")))
    centers = tuple(map(D, ("-1", "-0.15", "0", "0.25", "0.85", "1")))
    caps = tuple(map(D, ("1", "1.2", "3", "7", "100", "100000")))
    laws = [(a, b, 8 - a - b) for a in range(9) for b in range(9 - a)]
    assert len(laws) == 45
    tests = 0
    min_slack = D("Infinity")
    for n in sizes:
        root = D(n).sqrt()
        pmfs = []
        for law in laws:
            neg, _, pos = law
            mu = D(pos - neg) / 8
            variance = D(pos + neg) / 8 - mu**2
            weights = ternary_sum(n, law)
            assert sum((i - n) * w for i, w in enumerate(weights)) == n * mu * 8**n
            pmfs.append((variance, weights))

        for lam in scales:
            # Test the final one-market inequality directly. The left side
            # enumerates the clipped observations, without conditioning on signs.
            remainder = lam**3 / (3 * root)
            second_bound = (2 * lam**2).exp()
            targets = [
                ((lam**2 * variance / 2 - remainder).exp(), weights)
                for variance, weights in pmfs
            ]
            for center in centers:
                values = []
                for total in range(-n, n + 1):
                    z = lam * (D(total) - n * center) / root
                    values.append((z.exp() + (-z).exp()) / 2)
                for cap in caps:
                    clipped = [min(cap, val) for val in values]
                    penalty = second_bound / (4 * cap)
                    for target, weights in targets:
                        expected = sum(
                            val * w for val, w in zip(clipped, weights, strict=True)
                        ) / (8**n)
                        slack = expected + penalty - target
                        assert slack > 0, (n, lam, center, cap, weights, slack)
                        min_slack = min(min_slack, slack)
                        tests += 1
    assert tests == 64800
    print(f"decimal laws={len(laws)} clipping_checks={tests} min_slack={min_slack:.9g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check_twelve()
    with localcontext() as context:
        context.prec = 50
        check_clipping()
