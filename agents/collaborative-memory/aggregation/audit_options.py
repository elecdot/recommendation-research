"""Independent checks of the paid bit, the limiting risks and the sampler.

From the project root run
    uv run --locked --offline python agents/collaborative-memory/aggregation/audit_options.py

Equal priors, k=d, theta=1/2 and cost 1/10 in the acquisition model. The
separate boundary check uses exact row parity. All sample masses and
Bayes decisions in the enumerations use integer weights.
No empirical profiles or fitted parameters enter these checks.
"""

import csv
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit, ndtr, ndtri

from parity import score
from selective import PRICE, THETA, counts


def group_samples(k, b):
    """All unordered group samples, weighted by their numbers of orderings."""
    rows = list(product((-1, 1), repeat=k))
    pairs = list(combinations(range(k), 2))
    for group in combinations_with_replacement(rows, b):
        multiplicity = factorial(b) // prod(factorial(j) for j in Counter(group).values())
        single = tuple(map(sum, zip(*group)))
        pair = tuple(sum(x[i] * x[j] for x in group) for i, j in pairs)
        m = sum(prod(x) == 1 for x in group)
        yield single, pair, multiplicity * 3**m, multiplicity * 3**(b - m)


def enumerate_options(k, n, groups):
    """Compare both adaptive policies to the same best fixed Bayes policy."""
    assert n % groups == 0
    b = n // groups
    # Under each orientation the row masses are 3 or 1 over 2**(k+1).
    # The extra factor two accounts for the prior. Keep labelled groups.
    normalizer = 2 * (2 ** (k + 1)) ** n
    masses = defaultdict(lambda: [0, 0, 0])
    for sample in product(group_samples(k, b), repeat=groups):
        singles, pairs, plus, minus = zip(*sample)
        key = singles, tuple(map(sum, zip(*pairs)))
        p, q = prod(plus), prod(minus)
        cell = masses[key]
        cell[0] += p
        cell[1] += q
        cell[2] += min(p, q)  # unnormalized full-sample Bayes error
    assert tuple(map(sum, zip(*masses.values())))[:2] == (normalizer // 2,) * 2

    singles, pairs = zip(*masses)
    single = np.array(singles, dtype=float)
    total = np.column_stack([single.sum(axis=1), pairs])
    pooled, local = score(single, total, b, THETA)
    log_odds = pooled + local
    forecast = THETA * expit(-np.abs(log_odds))
    assert np.min(np.abs(forecast - PRICE)) > 1e-12

    # Costs in tenths of a hit, relative to using the full-sample action free.
    # With mass w, Bayes skip costs 5*(min(p,q)-z) and buying costs w.
    skipped = twice_score_skip = optimal = candidate = buy = predicted_buy = 0
    predicted_value = 0.0
    for (p, q, z), logit, value in zip(masses.values(), log_odds, forecast, strict=True):
        w = p + q
        loss = 5 * (min(p, q) - z)
        assert loss >= 0
        skipped += loss
        # Twice the sign error weight integrates an independent fair tie.
        twice_error = 2 * q if logit > 0 else 2 * p if logit < 0 else w
        twice_score_skip += 5 * (twice_error - 2 * z)
        optimal += min(w, loss)
        if loss > w:
            buy += w
        predicted_value += w * value
        if value > PRICE:
            predicted_buy += w
            candidate += w
        else:
            assert logit != 0
            candidate += 5 * ((q if logit > 0 else p) - z)
    best_fixed = min(normalizer, skipped)
    twice_fixed_score = min(2 * normalizer, twice_score_skip)
    assert optimal <= min(best_fixed, candidate) and 2 * best_fixed <= twice_fixed_score
    return (
        len(masses), buy / normalizer, predicted_buy / normalizer,
        skipped / (10 * normalizer), predicted_value / normalizer,
        (best_fixed - optimal) / (10 * normalizer),
        (best_fixed - candidate) / (10 * normalizer),
        (twice_fixed_score - 2 * candidate) / (20 * normalizer),
    )


def clean_error(k, n):
    """Compare exact Gram masses for noiseless parity without residue formulas."""
    bits = [1 << j for j in range(k)]
    masks = bits + [a | b for a, b in combinations(bits, 2)]
    # Add packed integer counts in base n+1, so digits never carry.
    packed = [
        sum((n + 1)**j for j, m in enumerate(masks) if x & m == m)
        for x in range(1 << k)
    ]
    laws = []
    for s in (0, 1):
        allowed = [v for x, v in enumerate(packed) if x.bit_count() % 2 == s]
        weights = Counter()
        for sample in combinations_with_replacement(allowed, n):
            weights[sum(sample)] += factorial(n) // prod(
                factorial(j) for j in Counter(sample).values()
            )
        assert weights.total() == 2**(n * (k - 1))
        laws.append(weights)
    common = laws[0] & laws[1]
    return len(common), common.total() / (2 * laws[0].total())


def mixture(k, tau):
    """Condition on the left side of each correlated Gaussian pair."""
    radius = np.log((THETA - PRICE) / PRICE)

    def metrics(r):
        a = THETA * np.sqrt(tau + r**2 / (1 - THETA**2))
        if a == 0:
            return np.array([0.5, 1.0, THETA / 2 - PRICE, 0.0])
        z = radius / (2 * a)
        wrong = ndtr(-a - z)
        paid = ndtr(-a + z) - wrong
        skip_gain = THETA * (ndtr(-a) - wrong) - PRICE * paid
        # Both tails can be tiny. Avoid subtracting two near-unit probabilities.
        buy_gain = PRICE * ndtr(a - z) - (THETA - PRICE) * wrong
        return np.array([ndtr(-a), paid, skip_gain, buy_gain])

    if k < 5:
        def integrand(r):
            return metrics(r) * np.sqrt(2 / np.pi) * r**2 * np.exp(-r**2 / 2)

        result, error = quad_vec(integrand, 0, np.inf, epsabs=1e-11, epsrel=1e-11)
        assert error < 1e-9
    else:
        result = metrics(0.0)
    err, paid, vs_skip, vs_buy = result
    return THETA * err, paid, min(vs_skip, vs_buy)


def check_limits():
    for name in ("selective", "peak", "price-curve", "parity-3", "parity-4", "parity-5"):
        with Path(__file__).with_name(name + ".csv").open() as source:
            for row in csv.DictReader(source):
                k = int(row.get("k", 5))
                tau = float(row["tau"])
                risk, paid, gain = mixture(k, tau)
                if name.startswith("parity"):
                    np.testing.assert_allclose(1 - risk / THETA, float(row["limit_joint"]),
                                               rtol=0, atol=1e-8)
                else:
                    keys = (("risk", "paid", "margin") if name == "price-curve"
                            else ("limit_value", "limit_buy", "limit_margin"))
                    np.testing.assert_allclose((risk, paid, gain), [float(row[x]) for x in keys],
                                               rtol=0, atol=1e-8)


def check_sampler():
    # Decode the bit stream explicitly and compare to the packed implementation.
    for k, b in product((3, 4, 5), (4, 8, 16, 64)):
        seed = [53, k, b]
        obs, totals, full = counts(k, 128, b, np.random.default_rng(seed), 16)
        words = np.random.default_rng(seed).bit_generator.random_raw((k + 1, 16, 2))
        bits = np.unpackbits(words.view(np.uint8), axis=2, bitorder="little")
        signs = 1 - 2 * bits.astype(int)
        target = 1 - 2 * ((bits[k - 1] + bits[k]) == 2)
        rows = np.concatenate([signs[:k - 1], (target * signs[:k - 1].prod(axis=0))[None]])
        singles = rows.reshape(k, 16, 128 // b, b).sum(axis=-1).transpose(1, 2, 0)
        pair = np.stack([(a * b).sum(axis=1) for a, b in combinations(rows, 2)], axis=1)
        np.testing.assert_array_equal(obs, singles)
        np.testing.assert_array_equal(totals, np.column_stack([rows.sum(axis=2).T, pair]))
        np.testing.assert_array_equal(full, np.sign(target.sum(axis=1)))


if __name__ == "__main__":
    assert THETA == 0.5 and PRICE == 0.1
    print("k n G tables buy_Bayes buy_score value forecast gain_Bayes gain_score gain_vs_score_fixed")
    cases = [(5, 2, 1), (5, 3, 1), (5, 4, 1), (4, 4, 1),
             (3, 4, 1), (3, 4, 2), (3, 4, 4), (3, 8, 1)]
    for case in cases:
        result = enumerate_options(*case)
        if case == (5, 2, 1):
            assert result[:4] == (528, 0, 0.375, 0)
            assert result[-3:] == (0, -0.0375, -0.0375)
        if case == (5, 4, 1):
            assert result[0] == 52100 and result[-2] < 0 < result[-3]
        print(*case, result[0], *(f"{x:.10g}" for x in result[1:]))
    for n in (1, 2, 3, 4, 8):
        common, err = clean_error(5, n)
        assert (err == 0) == (n % 4 != 0)
        print("clean k=5 (n, common tables, error)", n, common, err)
    check_sampler()
    check_limits()
    peak = (ndtri(PRICE / THETA) / THETA)**2
    print("limiting peak (tau, risk, paid, gain)", peak, *mixture(5, peak))
