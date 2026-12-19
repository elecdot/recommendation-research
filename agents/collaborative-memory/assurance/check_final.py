"""Recompute the paired comparison without calling either planner or simulator.

Use the independent seed replay and frozen-policy inversion from check_interval.
The revised bounds are reconstructed from scalar tests, 64 corners of the
mean box and all 4097 panel totals. Only the final comparisons read the CSV.
"""

import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

from check_interval import (
    B, CELLS, F, N, PAIRS, PRICE, SIGNS, XYZ, draw, gain, interval, panel_probability,
)


ELL = np.log(42 / .05)
RATES = np.exp2(np.arange(-3, 5)) / np.sqrt(B)
H = 2 * np.arange(N + 1) - N
FAIR = binom.pmf(np.arange(N + 1), N, .5) @ -np.expm1(-np.outer(H**2 / N, RATES))
CONTEXT = np.array([(XYZ[:, 0] == x) & (XYZ[:, 1] == y) for x, y in CELLS]).T
SCALED = 4 * CONTEXT * (F[:, None] - PRICE)
FEES = (.04, 0., .01, .1, .25)
CAPS = (0., .5, 1.)
NAMES = ("common_positive", "common_negative", "two_adverse_positive",
         "two_adverse_negative", "cancel_positive", "cancel_negative", "mixed_prefix",
         "below_price", "above_price", "dirichlet_0", "dirichlet_002",
         "dirichlet_010", "dirichlet_050", "dirichlet_1")


def revised(x):
    def lower(y):
        def gap(m):
            return np.log1p((y - m) / 2).sum() - ELL
        radius = np.sqrt(2 * ELL / B)
        a = max(-1., y.mean() - radius)
        return a if gap(a) <= 0 else brentq(gap, a, y.mean())

    box = [(lower(y), -lower(-y)) for y in x.T / N]
    corners = np.array(list(product(*box)))
    plus, minus = (np.array([(x[:, i] + s*x[:, j]) / 2 for i, j in PAIRS])
                   for s in (1, -1))
    z = np.vstack([plus, minus])
    raw = (z*z).mean(axis=1) / N
    w = raw - (N - 1) * (z.mean(axis=1) / N)**2
    u = w + 2 * (1 - 1/N) * (ELL + np.log(2)) / B
    c = 3 - 2/N
    den = -np.expm1(-c * RATES) / c
    centered = -np.expm1(-np.outer(u, RATES) - ELL/B) / den
    direct = -np.expm1(-np.outer(raw, RATES) - ELL/B) / FAIR
    upper = np.minimum(1., np.minimum(direct, centered).min(axis=1))
    t = np.array([1 - 2 * min(upper[3:]), 2 * min(upper[:3]) - 1])
    if t[0] > t[1]:
        t[:] = t.mean()
    caps = (1 + corners @ SIGNS.T).max(axis=0)
    return corners, *np.clip(t, -min(caps[F > 0]), min(caps[F < 0]))


def replay(i, rep):
    p, x, _ = draw(i, rep)
    mu, theta = p @ SIGNS, p @ F
    g, avg = gain(p), x.mean(axis=0) / N
    base = ((1 + SIGNS @ avg) / 8) @ SCALED
    panel = panel_probability(avg, theta)

    def risk(switch):
        return np.mean(abs(g) * np.where(g > 0, 1 - switch, switch))

    def policy(corners, lo, hi, clip):
        signed = (1 + corners @ SIGNS.T) / 8
        intercepts = signed @ SCALED
        left, right = intercepts.min(axis=0) + lo, intercepts.max(axis=0) + hi
        if clip:
            d = np.minimum(4, (4 * signed @ CONTEXT).max(axis=0))
            left, right = np.clip([left, right], -(1+PRICE)*d, (1-PRICE)*d)
        a, b = np.maximum(0., -left), np.maximum(0., right)
        prob = np.divide(b, a+b, out=np.zeros(4), where=a+b>0)
        r = np.maximum(a * prob, b * (1-prob))
        after = 1 / np.sqrt(B) + abs(intercepts - base).max(axis=0)
        change = r.mean() - np.minimum(r, after).mean()
        old, fresh = risk(prob), risk(np.where(after < r, panel, prob))
        covered = np.all((left <= g) & (g <= right))
        rows = []
        for fee, cap in product(FEES, CAPS):
            buy = cap if change > fee else 0.
            loss = (1 - buy) * old + buy * (fee + fresh)
            forecast = r.mean() - cap * max(0., change - fee)
            rows.append((buy, loss, forecast, covered, loss <= forecast + 1e-9))
        return np.array(rows)

    frozen = policy(*interval(x), False)[2::3, 1].repeat(3)
    corners, lo, hi = revised(x)
    new = policy(corners, lo, hi, True)
    cover = (np.all(corners.min(axis=0) <= mu) and
             np.all(mu <= corners.max(axis=0)) and lo <= theta <= hi)
    if cover:
        assert np.all(new[:, 3:])
    # Same-market products minus products from distinct markets.
    y = x / N
    same = y.T @ y
    separate = np.outer(y.sum(axis=0), y.sum(axis=0)) - same
    u = N * same / B - (N - 1) * separate / (B * (B - 1))
    common = np.mean([u[a, b] for a, b in PAIRS])
    assert np.array_equal(common + base > 1e-13, np.clip(common, -1, 1) + base > 1e-13)
    return (np.column_stack([new, frozen, new[:, 1] - frozen, np.full(len(new), cover)]),
            abs(common) > 1)


if __name__ == "__main__":
    with Path(__file__).with_name("comparison.csv").open() as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 210
    columns = ("buys", "expected_loss", "forecast", "gain_coverage", "forecast_holds",
               "frozen_loss", "delta", "moment_coverage")
    for i, name in enumerate(NAMES):
        samples, clipped = zip(*(replay(i, rep) for rep in range(256)), strict=True)
        sample = np.array(samples)
        group = [r for r in rows if r["scenario"] == name]
        assert [(float(r["fee"]), float(r["cap"])) for r in group] == list(product(FEES, CAPS))
        for suffix, stat in [("", sample.mean(axis=0)), ("_se", sample.std(axis=0, ddof=1)/16)]:
            reported = [[float(r[c + suffix]) for c in columns] for r in group]
            np.testing.assert_allclose(stat, reported, atol=1e-9, rtol=0)
        print(name, "moment coverage", int(sample[:, 0, -1].sum()),
              "Common clipped", sum(clipped), flush=True)
