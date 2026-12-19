"""Independent checks of the timing experiment. Uses only synthetic markets."""

import csv
import os
from fractions import Fraction
from itertools import combinations, product
from math import ceil, exp, pi, sqrt
from pathlib import Path

import numpy as np

import timing


ROOT = Path(__file__).resolve().parent
X = np.array(list(product((-1, 1), repeat=5)), dtype=np.int64)
PARITY = X.prod(axis=1)
SEED = 916334


def ordered():
    """An injective base-five key for J and the 15 binary counts at n=4."""
    x = (X + 1) // 2
    t = np.column_stack([x, *[x[:, i] * x[:, j] for i, j in combinations(range(5), 2)]])
    code = t @ 5 ** np.arange(1, 16) + (PARITY + 1) // 2
    sequence = np.array([0])
    for _ in range(4):
        sequence = np.add.outer(sequence, code).ravel()
    key, count = np.unique(sequence, return_counts=True)
    table, inv, bins = np.unique(key // 5, return_inverse=True, return_counts=True)
    j = key % 5
    ambig = bins == 2
    assert len(sequence) == 32**4 and len(table) == 52100 and sum(ambig) == 80
    np.testing.assert_array_equal(j[ambig[inv]], np.tile([0, 4], 80))
    assert np.all(count[ambig[inv]] == 24) and np.all(bins <= 2)

    def aggregate(terms):
        result = np.zeros(len(table), dtype=np.int64)
        np.add.at(result, inv, terms * count)
        return result

    signs = np.array([-3, -1, 1, 3])[:, None]
    mass = (4 + signs) ** j * (4 - signs) ** (4 - j)
    p = aggregate(mass.sum(axis=0))
    slope = (signs * mass).sum(axis=0)
    paid = aggregate(slope * np.sign(j - 2)) - p
    free = abs(aggregate(slope))
    assert sum(p) == 4 * 128**4 and np.all(paid != free)
    np.testing.assert_array_equal(paid > free, ambig)
    assert np.all(free[ambig] == 0)
    den = int(8 * sum(p))
    values = tuple(
        Fraction(int(v.sum()), den)
        for v in (paid, free, np.maximum(paid, free), 8 * p[ambig])
    )
    assert values == (
        Fraction(71, 1024), Fraction(100073, 524288),
        Fraction(1618553, 8388608), Fraction(11655, 1048576),
    )
    print("Ordered profiles, tables and ambiguous tables", len(sequence), len(table), sum(ambig))
    print("Always pay, best free, early, buy probability", *values)


def binomial(n, p):
    """Normalize the PMF by recurrence starting at the mode, without SciPy."""
    mode = int((n + 1) * p)
    mass = np.ones(n + 1)
    j = np.arange(mode, 0, -1)
    mass[:mode] = np.cumprod(j / (n + 1 - j) * ((1 - p) / p))[::-1]
    j = np.arange(mode + 1, n + 1)
    mass[mode + 1:] = np.cumprod((n + 1 - j) / j * (p / (1 - p)))
    return mass / mass.sum()


def check_residues():
    """Check the shrinking-magnitude counterexample at lambda=1."""
    limit = -sqrt(2 / pi) * exp(-0.5) * np.array([2.5, -0.5, -1.5, -0.5])
    for n in (128, 512, 2048, 8192, 32768):
        b = 1 / sqrt(n)
        j = np.arange(n + 1)
        mass = binomial(n, (1 + b) / 2)
        q = b / 4 * np.sign(j - n // 2) * (mass - mass[::-1])
        vr = 4 * np.bincount((j - n // 2) % 4, weights=q)
        deviation = n**1.5 * (vr - q.sum())
        assert np.max(abs(deviation - limit)) < 12 / n
        print("Residues centered at n/2 and scaled by n^(3/2)", n, deviation)


def check_odds():
    """Use the exact remainder of the geometric series in the odds variable."""
    for n in (128, 512, 2048):
        j = np.arange(n + 1)
        theta = np.linspace(-0.75, 0.75, 301)
        p = (1 + theta) / 2
        pmf = np.stack([binomial(n, v) for v in p])
        q = np.sign(j - n // 2)[:, None] * np.eye(4)[j % 4]
        target = theta[:, None] * (pmf @ q)
        for terms in (1, 2, 4, 6):
            coef = np.stack([timing.odds_coefficients(n, terms, r) for r in range(4)], axis=1)
            valid = (j * 16 >= n) & (j * 16 <= 15 * n) & (j + terms - 1 <= n)
            ratio = (j / n - p[:, None]) / (1 - p[:, None])
            remainder = np.where(valid, -2 * (1 - p[:, None]) * ratio**terms, theta[:, None])
            error = target - pmf @ coef
            np.testing.assert_allclose(error, (pmf * remainder) @ q, atol=2e-13, rtol=0)
            print("Odds n, K, max |coef|, max |error|", n, terms, abs(coef).max(), abs(error).max())


def audit_probability(n, lv, lm, v, m2):
    """Condition on the M2 bits, then sum the upper binomial tail for V."""
    a = binomial(lv, 0.5 + v)
    b = binomial(lm, (1 + m2) / 2)
    k = np.flatnonzero(b > 1e-21)
    assert abs(b[k].sum() - 1) < 1e-13
    tail = np.r_[np.cumsum(a[::-1])[::-1], 0]
    slopes = 2 * lv * np.maximum(0, 2 * k - lm)
    base = 3 * lv * lm * n**2

    def probability(value):
        assert base + int(slopes.max()) * int(value.max(initial=0)) < 2**63
        # Buy iff x > (3 lv lm n^2 + 2 lv max(0,2k-lm) |A(y)|) / (4 lm n^2).
        lower = 1 + (base + value[:, None] * slopes[None, :]) // (4 * lm * n**2)
        return tail[np.minimum(lower, lv + 1)] @ b[k]

    return probability


def strong_sign(n, magnitude):
    """Even-n fair-tie majority has the same mean as odd n-1 majority."""
    mass = binomial(n - 1, (1 + magnitude) / 2)
    return magnitude * (0.5 - mass[:n // 2].sum())


def direct_markets(row):
    """Draw full profile histograms. Flipping one column leaves all gains invariant."""
    n = int(row["n"])
    reps = int(row["markets"])
    horizon = n * n
    audits = ceil(n**1.25)
    lv, lm = audits // 2, audits - audits // 2
    low, high = strong_sign(n, 0.25), strong_sign(n, 0.75)
    v = 0.25 + 0.375 / sqrt(n)
    heavy = (v - low) / (high - low)
    m2 = 0.0625 + 0.5 * heavy
    assert int(row["B"]) == horizon and int(row["first_audits"]) == audits
    assert abs(heavy - float(row["prob_heavy"])) < 6e-11
    assert abs(m2 - float(row["m2"])) < 6e-11
    freq = audit_probability(n, lv, lm, v, m2)
    if n == 64:
        # x=76, k=61 gives the exact threshold |A(y)|=2048. The policy skips ties.
        assert (4 * 76 - 3 * lv) * lm * n**2 == 2 * lv * (2 * 61 - lm) * 2048
        replay_rng = np.random.default_rng([timing.SEED, n])
        batches = [timing.market_batch(n, min(reps - i, 4096), replay_rng, heavy)
                   for i in range(0, reps, 4096)]
        score, paid, free = (np.concatenate(v) for v in zip(*batches, strict=True))
        unique, inverse = np.unique(abs(score), return_inverse=True)
        p = freq(unique)[inverse]
        gain = (1 - audits / horizon) * (p * paid + (1 - p) * free) - 0.25 * audits / horizon
        assert abs(gain.mean() - float(row["adaptive"])) < 6e-12
        assert abs(p.mean() - float(row["purchase_rate_after_audit"])) < 6e-11
        print("Timing-seed n=64 boundary hits, adaptive gain, buy rate", sum(abs(score) == 2048),
              gain.mean(), p.mean())
    rng = np.random.default_rng([SEED, n])
    total = []
    pairs = (X[:, :, None] * X[:, None, :]).reshape(32, 25)
    for start in range(0, reps, 4096):
        size = min(reps - start, 4096)
        heavy_count = rng.binomial(size, heavy)
        for count, b in ((heavy_count, 0.75), (size - heavy_count, 0.25)):
            hist = rng.multinomial(n, (1 + b * PARITY) / 32, size=count)
            vote = hist @ PARITY
            y = hist @ X
            pair = (hist @ pairs).reshape(count, 5, 5)
            score = np.zeros(count, dtype=np.int64)
            for i in range(5):
                j, k, r, s = [d for d in range(5) if d != i]
                score += y[:, i] * (
                    pair[:, j, k] * pair[:, r, s] + pair[:, j, r] * pair[:, k, s]
                    + pair[:, j, s] * pair[:, k, r]
                )
            buy = freq(abs(score))
            paid = b * np.sign(vote) / 2 - 0.25
            free = b * np.sign(score) / 2
            known = np.where(abs(score) * m2 < 2 * n**2 * (v - 0.25), paid, free)
            adaptive = (1 - audits / horizon) * (buy * paid + (1 - buy) * free) - 0.25 * audits / horizon
            total.append(np.stack((paid, free, known, adaptive, adaptive - free, buy), axis=1))
    values = np.concatenate(total)
    keys = ["always_pay", "free", "known_threshold", "adaptive", "versus_free", "purchase_rate_after_audit"]
    stated = np.array([float(row[key]) for key in keys])
    reported_se = np.array([0, *[float(row[k + "_se"]) for k in ("free", "known", "adaptive", "versus_free")], 0])
    mean = values.mean(axis=0)
    se = values.std(axis=0, ddof=1) / sqrt(reps)
    reported_se[-1] = se[-1]
    z = (mean - stated) / np.hypot(reported_se, se)
    assert max(abs(z)) < 6
    print("Multinomial n, average gains, paired gap, buy rate", n, mean)
    print("Differences divided by combined Monte Carlo SE", z)


def run():
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    ordered()
    check_residues()
    check_odds()
    with (ROOT / "timing.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            replay = timing.test_timing(int(row["n"]), int(row["markets"]))
            assert {key: f"{v:.10g}" if isinstance(v, float) else str(v) for key, v in replay.items()} == row
            direct_markets(row)


if __name__ == "__main__":
    run()
