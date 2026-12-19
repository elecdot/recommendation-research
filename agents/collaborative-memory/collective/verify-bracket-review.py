"""Numerical checks for bracket-review.md. All angles are in radians."""

from itertools import product
from math import asin, ceil, cos, exp, log, log1p, pi, prod, sin, sqrt, tan

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta, betainc, betaincinv


def integral(fun, left, right):
    if left >= right:
        return 0.0
    return quad(fun, left, right, epsabs=1e-25, epsrel=5e-13, limit=256)[0]


def check_caps():
    diff = 0.0
    hess = 0.0
    worst = 0.0
    checks = active = supports = comparisons = 0
    for p in (3, 4, 5, 8, 13, 32, 64):
        m = p - 2
        normalizer = beta(0.5, (p - 1) / 2)

        def area(t):
            assert 0 <= t <= pi / 2
            return betainc((p - 1) / 2, 0.5, sin(t) ** 2) / 2

        def density(s):
            return sin(s) ** m / normalizer

        def tail(z):
            return betainc(m / 2, 0.5, max(0, 1 - z * z)) / 2

        def half_width(b):
            return asin(sqrt(betaincinv(0.5, (p - 1) / 2, b)))

        def errors(t, b):
            # Integrate first over the boundary of the decision plane.
            r = half_width(b)
            if t <= r:
                return (0.0,) * 5

            def psi_prime(s):
                return max(0, 1 - (sin(r) / sin(s)) ** 2) ** (m / 2) / pi

            u = area(t)
            psi = integral(psi_prime, r, t)
            loss = integral(lambda s: (1 - area(s) / u) * psi_prime(s), r, t)
            boundary = integral(
                lambda s: density(s) / u * tail(tan(r) / tan(s)), r, t
            )
            z = tan(r) / tan(t)
            gap = tail(z) - boundary
            bound = normalizer / (2 * pi) * max(0, 1 - z * z) ** (m / 2)
            return psi, loss, boundary, gap, bound

        for b, t in product(
            (0, 1 / 512, 1 / 128, 0.1, 0.3, 0.75),
            (0.001, 0.015, 0.03, 0.11, 0.2, 0.6, pi / 4),
        ):
            r = half_width(b)
            psi, loss, boundary, gap, bound = errors(t, b)
            # Integrate instead on the two signed latitudes of the input.
            reference = integral(
                lambda s: 2 * cos(s) ** m * tail(tan(s) / tan(t)) / normalizer,
                r,
                t,
            )
            diff = max(diff, abs(psi - reference))
            assert 0 <= loss <= psi + 1e-12
            assert 0 <= boundary <= 0.5 + 1e-12
            assert -1e-12 <= gap <= bound + 1e-12
            if bound > 1e-14:
                hess = max(hess, gap / bound)
                active += 1
            checks += 1

        for epsilon, t0 in product((0, 1 / 512, 1 / 128), (0.004, 0.012, 0.022)):
            psi, delta, slope, _, _ = errors(t0, epsilon)
            if not (delta > 0 and epsilon + delta <= 1 / 64):
                continue
            assert psi + slope * epsilon <= 0.3 * slope + 1e-13
            supports += 1
            for b, t in product(
                (0, 0.8 * epsilon, epsilon, 1.2 * epsilon, 0.1, 0.3, 0.9),
                (0.7 * t0, t0, 1.25 * t0, 0.4, pi / 4, 1.0, 1.4),
            ):
                # The tangent in (reciprocal area, rejection probability).
                tangent = psi - (psi - delta) * area(t0) / area(t)
                tangent -= slope * (b - epsilon)
                actual = errors(t, b)[1]
                worst = max(worst, tangent - actual)
                comparisons += 1

        if p == 4:
            # Deliberately leave the local convexity domain.
            b = 1 - 2 * area(pi / 8)
            _, _, _, gap, bound = errors(pi / 2, b)
            assert abs(gap - 3 / 8) < 1e-12 and abs(bound - 1 / 4) < 1e-12
    assert diff < 1e-12 and worst < 1e-12
    print(f"integrals {checks}, maximum absolute difference {diff:.4g}")
    print(f"interior Hessians {active}, largest D/Q {hess:.7f}")
    print(f"support points {supports}, comparisons {comparisons}, excess {worst:.4g}")
    print("outside convexity domain p=4, D=3/8 > Q=1/4")


def check_grid():
    count = thresholds = 0
    for p in range(3, 9):
        delta = 1 / 29
        rho = delta * sqrt(p)
        v = np.arange(1.0, p + 1)
        v /= np.linalg.norm(v)
        base = np.floor(v / delta)
        frac = v / delta - base
        outcomes = []
        for bits in product((0, 1), repeat=p):
            w = (base + bits) * delta
            prob = prod(f if bit else 1 - f for bit, f in zip(bits, frac))
            assert abs(np.linalg.norm(w) - 1) <= rho
            outcomes.append((w, prob))
        mean = sum(w * prob for w, prob in outcomes)
        assert np.allclose(mean, v, rtol=0, atol=1e-13)
        count += len(outcomes)
        for x in (v, np.ones(p), (-1.0) ** np.arange(p), np.arange(p, 0, -1)):
            x = x / np.linalg.norm(x)
            tails = [(abs((w - v) @ x) / delta, prob) for w, prob in outcomes]
            cumulative = 0.0
            for z, prob in sorted(tails, reverse=True):
                cumulative += prob
                assert z <= sqrt(p) + 1e-13
                assert cumulative <= 2 * exp(-2 * z**2) + 1e-12
                thresholds += 1
            assert abs(log(cumulative)) < 1e-12
    print(f"rounding outcomes {count}, projection tails {thresholds}")


def check_layers():
    count = levels = 0
    max_mass = max_cost = 0.0
    for p in (3, 4, 7, 16, 32, 48):
        alpha = 1 + 2 / p
        lam = 1 - 1 / (12 * p)

        def area(t):
            return betainc((p - 1) / 2, 0.5, sin(t) ** 2) / 2

        def psi(t, b):
            k = sqrt(betaincinv(0.5, (p - 1) / 2, b))
            return integral(
                lambda s: max(0, 1 - (k / sin(s)) ** 2) ** ((p - 2) / 2) / pi,
                asin(k),
                t,
            )

        def radius(e, d):
            if d == 0:
                return asin(sqrt(betaincinv(0.5, (p - 1) / 2, e)))
            return brentq(lambda t: psi(t, e) - d, 0, pi / 4, xtol=1e-17)

        for a, fraction in product((1 / 64, 0.001, 0.0001), (0, 0.0001, 0.12, 0.5, 0.99, 1)):
            e, d = a * (1 - fraction), a * fraction
            base = area(radius(e, d))
            angle = radius(lam * e, lam * d)
            assert area(angle) >= exp(-1 / 3) * base
            price = lam
            survival = 1.0
            cost = 0.0
            states = 1
            last = 0.0
            j = 0
            while price * a < 0.25:
                mass = area(angle)
                assert angle < pi / 4 and mass >= sqrt(3) * last
                assert psi(angle, price * e) <= price * d + 1e-13
                draws = ceil(log(32) / mass)
                miss = exp(draws * log1p(-mass))
                assert miss <= 1 / 32 + 1e-14
                cost += price * survival * (1 - miss)
                survival *= miss
                states += draws
                price *= alpha
                angle *= alpha
                last = mass
                j += 1
            cost += 8 * price * survival
            assert j >= p + 1 and cost < 1 and states * base <= 16
            max_mass = max(max_mass, states * base)
            max_cost = max(max_cost, cost)
            count += 1
            levels += j
    print(f"layered codes {count}, levels {levels}, max M F {max_mass:.6f}, max cost {max_cost:.7f}")


if __name__ == "__main__":
    check_caps()
    check_grid()
    check_layers()
