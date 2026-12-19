"""Deterministic checks for interval-review.md. No read of experiment output.

Exact small laws test the moment and Laplace inequalities. A separate
implementation then replays selected archives under protocol 5e64b49.
Only the final comparisons use the two modules under review.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, expm1, log, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

import policy
import simulate


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def check_centered():
    """Sum the actual convolution law, including non-ternary values and shifts."""
    checked = exact = 0
    for counts in compositions(4, 5):
        row = {Q(i - 2, 2): Q(m, 4) for i, m in enumerate(counts) if m}
        mu, r, m3, m4 = (sum(p * z**j for z, p in row.items()) for j in range(1, 5))
        v = r - mu**2
        law = {Q(0): Q(1)}
        for n in range(1, 7):
            updated = {}
            for s, mass in law.items():
                for z, p in row.items():
                    updated[s + z] = updated.get(s + z, 0) + mass * p
            law = updated
            C = 3 - Q(2, n)
            fourth = sum(p * (s - n * mu) ** 4 / n**2 for s, p in law.items())
            assert fourth <= (4 if n == 1 else C) * v
            assert (m3 - mu * r) ** 2 <= 4 * r * (1 - r) ** 2
            for c in {mu, Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(1)}:
                w = r + (n - 1) * (mu - c) ** 2
                first = second = Q(0)
                for s, p in law.items():
                    u = ((s - (n - 1) * c) ** 2 + (n - 1) * c**2) / n
                    first += p * u
                    second += p * u**2
                a = 2 * (n - 1) * (mu - c)
                assert first == w
                assert n * (second - w**2) == (
                    m4 - r**2 + 2 * a * (m3 - r * mu) + a**2 * v + 2 * (n - 1) * v**2
                )
                assert r * second <= C * w**2
                if r == 1 and c == mu == 0:
                    assert second == C
                    exact += 1
                checked += 1
    assert exact == 6
    print(f"centered rational checks={checked}, fair equalities={exact}")


def fair(n, x):
    return sum(comb(n, i) * x ** ((n - 2 * i) ** 2) for i in range(n + 1)) / 2**n


def check_raw():
    """x = exp(-lambda/n), including the limiting zero-count test."""
    checked = 0
    for n in (2, 4, 6, 8):
        for x in (Q(0), Q(1, 2), Q(15, 16)):
            d = 1 - fair(n, x)
            for k in range(n + 1):
                assert fair(k, x) <= 1 - Q(k, n) * d
            for neg, zero, pos in compositions(8, 3):
                # Coefficients of the probability generating polynomial of S+n.
                a = np.array([1], dtype=object)
                for _ in range(n):
                    a = np.convolve(a, [neg, zero, pos])
                laplace = sum(int(p) * x ** ((i - n) ** 2) for i, p in enumerate(a)) / 8**n
                assert laplace <= 1 - Q(neg + pos, 8) * d
                if zero == 8 or neg == pos == 4:
                    assert laplace == 1 - Q(neg + pos, 8) * d
                checked += 1
    # For n=3 the iid law (.45, .10, .45) already puts too much mass at zero.
    p_zero = Q(1, 10) ** 3 + 6 * Q(9, 20) ** 2 * Q(1, 10)
    assert p_zero > Q(1, 10) + Q(9, 10) * fair(3, Q(1, 100))
    print(f"raw rational checks={checked}, odd-size negative control passed")


N, B, PRICE = 128, 4096, 0.10
XYZ = 2 * ((np.arange(8)[:, None] >> np.array([2, 1, 0])) & 1) - 1
SIGNS = np.column_stack([XYZ, XYZ[:, 0] * XYZ[:, 1], XYZ[:, 0] * XYZ[:, 2],
                         XYZ[:, 1] * XYZ[:, 2]])
F = XYZ.prod(axis=1)
CELLS = tuple(product((-1, 1), repeat=2))
PAIRS = ((0, 5), (1, 4), (2, 3))
ELL = log(600)
PANEL = 2 * np.arange(B + 1) / B - 1


def draw(i, rep):
    rng = np.random.default_rng([616807, i, rep])
    if i >= 9:
        s = [0, .02, .1, .5, 1][i - 9]
        p = rng.dirichlet(np.ones(8))
        laws = (1 - s) * p + s * rng.dirichlet(np.ones(8), 8)
    else:
        t = [.35, -.35, .35, -.35, .35, -.35, .15, .08, .12][i]
        means = [np.zeros(6)]
        if 2 <= i <= 5:
            shift = sqrt((.45 if i < 4 else .35) / (N - 1))
            for j, (a, b) in enumerate(PAIRS):
                if i < 4 and j == rep % 3:
                    continue
                direction = np.zeros(6)
                direction[a], direction[b] = shift, -np.sign(t) * shift
                means = [m + sign * direction for m in means for sign in (-1, 1)]
        if i == 6:
            means = [np.array([0, 0, .42, 0, .08, 0]) + np.array(v + (0,)) * .02
                     for v in product((-1, 1), repeat=5)]
        laws = np.array([(1 + (SIGNS * m).sum(axis=1) + F * t) / 8 for m in means])
    types = rng.integers(len(laws), size=B)
    counts = rng.multinomial(N, laws[types]) @ SIGNS
    truth = laws.mean(axis=0)
    bit = 2 * rng.binomial(B, (1 + truth @ F) / 2) / B - 1
    return truth, counts, bit


def interval(counts):
    """Invert scalar tests by root finding and an explicit 64-corner search."""
    def lower(y):
        def gap(m):
            if m == 1 and min(y) == -1:
                return -np.inf
            return np.log(1 + (y - m) / 2).sum() - ELL
        return -1. if gap(-1) <= 0 else brentq(gap, -1., 1.)

    def square(s):
        lam, rate = sqrt(ELL / (2 * B)), sqrt(2 * ELL / (3 * B))
        raw = np.mean(s**2) / N
        centered = raw - (N - 1) * (s.mean() / N)**2
        a = expm1(-lam * (centered + 2 * log(1200) / B) - ELL / B)
        a /= expm1(-lam * (1 - 4 * lam))
        p = binom.pmf(np.arange(N + 1), N, .5)
        h = (2 * np.arange(N + 1) - N)**2 / N
        u = expm1(-rate * raw - ELL / B) / (p @ np.expm1(-rate * h))
        return min(a, u, 1.)

    bounds = np.array([(lower(y), -lower(-y)) for y in counts.T / N])
    corners = np.array(list(product(*bounds)))
    caps = (1 + corners @ SIGNS.T).max(axis=0)
    lo, hi = -min(caps[F > 0]), min(caps[F < 0])
    for a, b in PAIRS:
        lo = max(lo, 1 - 2 * square((counts[:, a] - counts[:, b]) / 2))
        hi = min(hi, 2 * square((counts[:, a] + counts[:, b]) / 2) - 1)
    if lo > hi or np.any(bounds[:, 0] > bounds[:, 1]):
        return np.array(list(product((-1., 1.), repeat=6))), -1., 1.
    return corners, lo, hi


def gain(mass):
    """Four times the original expected hit change, including the switch fee."""
    return 4 * np.array([sum(mass[j] * ((1 if z == a * b else -1) - PRICE)
                              for j, (x, y, z) in enumerate(XYZ) if (x, y) == (a, b))
                         for a, b in CELLS])


def base(mu):
    return gain((1 + SIGNS @ mu) / 8)


def panel_probability(mu, t):
    # Sum all 4097 possible outcomes. Ties skip, as in the frozen contract.
    return binom.pmf(np.arange(B + 1), B, (1 + t) / 2) @ (
        PANEL[:, None] + base(mu) > 1e-13
    )


def decision(left, right, after):
    bad = np.maximum(-left, 0.)
    good = np.maximum(right, 0.)
    q = np.divide(good, bad + good, out=np.zeros(4), where=bad + good > 0)
    before = np.maximum(q * bad, (1 - q) * good)
    trigger = before.mean() - np.minimum(before, after).mean()
    return q, before, trigger


def comparators(counts, mu):
    # Same-market minus distinct-market products, computed by matrix products.
    y = counts / N
    same = y.T @ y
    separate = np.outer(y.sum(axis=0), y.sum(axis=0)) - same
    estimates = N * same / B - (N - 1) * separate / (B * (B - 1))
    plug = np.clip(np.mean([estimates[a, b] for a, b in PAIRS]), -1, 1)
    radius = np.clip(np.trace(estimates) / 6 - 1, 0, 1)
    # Max entropy equates the two products of four atom probabilities.
    raw = 1 + SIGNS @ mu
    def balance(t):
        return np.prod(raw[F > 0] + t) - np.prod(raw[F < 0] - t)
    ent = brentq(balance, -min(raw[F > 0]), min(raw[F < 0]), xtol=1e-15)
    return plug, radius, ent


def replay(i, rep):
    truth, counts, bit = draw(i, rep)
    mu = counts.sum(axis=0) / (B * N)
    t = truth @ F
    corners, low, high = interval(counts)
    b = np.array([base(m) for m in corners])
    left, right = b.min(axis=0) + low, b.max(axis=0) + high
    g = gain(truth)
    after = np.max(abs(b - base(mu)), axis=0) + 1 / sqrt(B) + 1e-13
    q, before, trigger = decision(left, right, after)
    plug, radius, ent = comparators(counts, mu)
    dq, dbefore, dtrigger = decision(
        b.min(axis=0) + max(-1, plug - radius),
        b.max(axis=0) + min(1, plug + radius), after
    )
    probs = panel_probability(mu, t)
    cover = (np.all(corners.min(axis=0) <= truth @ SIGNS)
             and np.all(corners.max(axis=0) >= truth @ SIGNS) and low <= t <= high
             and np.all(left <= g) and np.all(g <= right))

    def regret(switch):
        return np.mean(abs(g) * np.where(g > 0, 1 - switch, switch))

    # Compare with the implementation only after computing reference values.
    est, lower, upper, tl, th = policy.aggregate(counts, N)
    np.testing.assert_allclose([mu, corners.min(axis=0), corners.max(axis=0)],
                               [est, lower, upper], atol=3e-11, rtol=0)
    np.testing.assert_allclose([tl, th], [low, high], atol=2e-10, rtol=0)
    actual = policy.plan(counts, N, PRICE, B)
    np.testing.assert_allclose(
        [actual.lower, actual.upper, actual.probability, actual.current_loss, actual.audited_loss],
        [left, right, q, before, after], atol=2e-9, rtol=0,
    )
    np.testing.assert_allclose([*policy.common_model(counts, N), policy.max_entropy(mu)],
                               [plug, radius, ent], atol=1e-12, rtol=0)
    np.testing.assert_allclose(simulate.integrate(mu, t), probs, atol=5e-11, rtol=0)
    rows = list(simulate.trial(i, rep))
    assert [r["fee"] for r in rows] == [.04, 0., .01, .10, .25]
    bought = 0
    for row in rows:
        fee = row["fee"]
        buy = trigger > fee
        update = buy & (after < before)
        final = np.where(update, base(mu) + bit > 1e-13, q)
        averaged = np.where(update, probs, q)
        expected = regret(averaged) + fee * buy
        forecast = min(before.mean(), np.minimum(before, after).mean() + fee)
        assert buy == row["buy"] and cover == row["coverage"]
        np.testing.assert_allclose(actual.execute(fee, bit), final, atol=2e-9, rtol=0)
        assert row["certified_cells"] == np.sum((left >= 0) | (right <= 0))
        assert row["false_cells"] == np.sum(((left >= 0) & (g < -1e-13))
                                            | ((right <= 0) & (g > 1e-13)))
        assert not cover or expected <= forecast + 1e-12
        np.testing.assert_allclose(
            [row[k] for k in ("theta", "trigger", "certified", "certified_expected",
                              "forecast", "never", "always_mean", "default")],
            [t, trigger, regret(final) + fee * buy, expected, forecast, regret(q),
             regret(probs), regret(0.)], atol=4e-10, rtol=0,
        )
        dbuy = dtrigger > fee
        assert dbuy == row["diagonal_buy"]
        dupdate = dbuy & (after < dbefore)
        audit = base(mu) + bit > 1e-13
        np.testing.assert_allclose(
            [row[k] for k in ("diagonal_trigger", "diagonal", "diagonal_expected",
                              "maxent", "plug", "popular", "always")],
            [dtrigger, regret(np.where(dupdate, audit, dq)) + fee * dbuy,
             regret(np.where(dupdate, probs, dq)) + fee * dbuy,
             regret(base(mu) + ent > 1e-13), regret(base(mu) + plug > 1e-13),
             regret(np.array([x*y for x, y in CELLS]) * mu[2] > 0), regret(audit) + fee],
            atol=4e-10, rtol=0,
        )
        bought += int(buy)
    return bought


if __name__ == "__main__":
    check_centered()
    check_raw()
    for mu in (np.zeros(6), *SIGNS):
        for t in (-1., -.4, 0., .4, 1.):
            np.testing.assert_allclose(simulate.integrate(mu, t), panel_probability(mu, t),
                                       atol=5e-11, rtol=0)
    cases = [(i, 0) for i in range(14)] + list(product((2, 3), (1, 2)))
    purchases = sum(replay(i, rep) for i, rep in cases)
    assert 0 < purchases < 5 * len(cases)
    print(f"panel boundaries=45, archives={len(cases)}, fees={5*len(cases)}, buys={purchases}")
