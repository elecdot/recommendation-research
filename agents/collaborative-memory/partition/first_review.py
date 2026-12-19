"""Exact synthetic checks. Optional independent replays of previously analyzed files."""

import csv
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import ceil, comb, floor, fsum, gcd, isclose, log, prod, sqrt
from pathlib import Path

import numpy as np

R = range(4)
SIGN = (1, -1, -1, 1)


def visible(c):
    return sum(c), c[2] + c[3], c[1] + c[3]


def laws(rows):
    """Enumerate assignments directly and retain only the three visible sums per group."""
    per_cell = []
    for sizes in zip(*rows):
        outcomes = []
        for counts in product(*(range(m + 1) for m in sizes)):
            ways = prod(comb(m, c) for m, c in zip(sizes, counts))
            outcomes.append((sum(counts), counts, ways))
        per_cell.append(outcomes)
    result = defaultdict(Counter)
    for entries in product(*per_cell):
        k, cells, multiplicities = zip(*entries)
        y = tuple(visible(c) for c in zip(*cells))
        result[k][y] += prod(multiplicities)
    return result


def projected(rows, v):
    totals = tuple(map(sum, zip(*rows)))
    q = [F(SIGN[i], totals[i]) / v[i] for i in R]
    d = sum(map(abs, q))
    slope = d
    coeff = []
    for row in rows:
        w = q.copy()
        if all(row):
            a = [F(SIGN[i], row[i]) / v[i] for i in R]
            scale = d / sum(map(abs, a))
            slope -= d * scale
            w = [qi - scale * ai for qi, ai in zip(q, a)]
        else:
            i = row.index(0)
            w[i] -= SIGN[i] * d
        assert w[3] == w[1] + w[2] - w[0]
        coeff.append((w[0], w[2] - w[0], w[1] - w[0]))
    return d, slope, coeff


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def linear_estimate(y, k0, totals, v, projection):
    d, slope, coeff = projection
    stat = sum(dot(x, c) for x, c in zip(y, coeff))
    return stat / slope - sum(
        F(SIGN[i] * k0[i], totals[i]) / v[i] for i in R
    ) / d


def nonlinear_estimate(y, k0, totals, b, degree, g, t):
    # Two visible centered counts, one for A=a and one for B=b.
    c, ac, bc = (x - t * mu for x, mu in zip(y[g], visible(k0)))
    cells = [(c - ac) * (c - bc), (c - ac) * bc, ac * (c - bc), ac * bc]
    u = [cells[i] * (totals[i] - 1) / (t * (1 - t)) for i in R]
    if degree == 2:
        s = next(i for i in R if b[i] != b[0])
        adjusted = [u[i] - k0[i] * (totals[i] - k0[i]) for i in R]
        return (adjusted[0] - adjusted[s]) / (b[0] - b[s])
    s = next(i for i in R if totals[i] != totals[0])
    third = [SIGN[i] * u[i] * c * (totals[i] - 2) / (1 - 2 * t) for i in R]
    return F(b[0], 2) - 2 * (third[0] - third[s]) / (totals[0] ** 2 - totals[s] ** 2)


def variance(rows, k, law, v):
    totals = tuple(map(sum, zip(*rows)))
    k0 = [k[i] - SIGN[i] * k[3] for i in R]
    projection = projected(rows, v)
    d, slope, _ = projection
    risk = sum(
        ways * (linear_estimate(y, k0, totals, v, projection) - k[3]) ** 2
        for y, ways in law.items()
    ) / law.total()
    return risk, 1 / slope - 1 / d


def check(rows, stats):
    totals = tuple(map(sum, zip(*rows)))
    conditional = laws(rows)
    fibres = defaultdict(list)
    for k, law in conditional.items():
        assert law.total() == prod(comb(m, a) for m, a in zip(totals, k))
        fibres[visible(k)].append(k)
    v = (1,) * 4
    projection = projected(rows, v)
    d, slope, _ = projection
    assert 0 <= slope <= d
    t = [F(sum(row), sum(totals)) for row in rows]
    proportional = all(
        row[i] == t[g] * totals[i] for g, row in enumerate(rows) for i in R
    )
    assert proportional == (slope == 0)
    assert (slope == d) == all(0 in row for row in rows)
    g = next((i for i, share in enumerate(t) if share != F(1, 2)), 0)
    stats["designs"] += 1
    for ks in fibres.values():
        if len(ks) == 1:
            continue
        k0 = [ks[0][i] - SIGN[i] * ks[0][3] for i in R]
        b = [SIGN[i] * (totals[i] - 2 * k0[i]) for i in R]
        if slope:
            degree = 1
        elif len(rows) == 1:
            degree = None
        elif len(set(b)) > 1:
            degree = 2
        elif t[g] != F(1, 2) and len(set(totals)) > 1:
            degree = 3
        else:
            degree = None
        stats[f"degree {degree}"] += 1
        collision = False
        for k, other in combinations(ks, 2):
            first, second = conditional[k], conditional[other]
            n, n_other = first.total(), second.total()
            same = all(
                first[y] * n_other == second[y] * n for y in first.keys() | second.keys()
            )
            complementary = all(k[i] + other[i] == totals[i] for i in R)
            endpoint = all(k[i] in (0, totals[i]) for i in R)
            expected = len(rows) == 1 or (
                proportional and complementary and (t[g] == F(1, 2) or endpoint)
            )
            assert same == expected
            stats["pairs"] += 1
            stats["same law"] += same
            collision |= same
        assert collision == (degree is None)
        if degree is None:
            continue
        for k in ks:
            law = conditional[k]
            mean = 0
            for y, ways in law.items():
                if degree == 1:
                    estimate = linear_estimate(y, k0, totals, v, projection)
                else:
                    estimate = nonlinear_estimate(y, k0, totals, b, degree, g, t[g])
                mean += ways * estimate
            assert mean == k[3] * law.total()
            stats["unbiased"] += 1


def synthetic():
    stats = Counter()
    check(((1, 1, 1, 1),), stats)
    for columns in product(((0, 1), (1, 0), (1, 1)), repeat=4):
        rows = tuple(zip(*columns))
        if all(map(sum, rows)):
            check(rows, stats)
    for base in ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 1, 1, 3)):
        for ratios in ((1, 1), (1, 2), (1, 1, 1)):
            rows = tuple(tuple(a * t for a in base) for t in ratios)
            if rows != ((1, 1, 1, 1),) * 2:
                check(rows, stats)
    rows = ((1, 2, 1, 2), (3, 2, 3, 2))
    check(rows, stats)
    assert all(stats[f"degree {d}"] for d in (None, 1, 2, 3))
    print(dict(stats))
    k = (1, 2, 2, 1)
    law = laws(rows)[k]
    v = tuple(F(a * (4 - a), 12) for a in k)
    homogeneous, _ = variance(rows, k, law, (1,) * 4)
    weighted, proxy = variance(rows, k, law, v)
    assert weighted == proxy < homogeneous
    print("conditional variance, unit and oracle weights", homogeneous, weighted)


@lru_cache(None)
def inflation(n):
    s = n // 2
    return n * (n - s) / s * fsum(1 / j**2 for j in range(n - s, n))


def replay_intervals(cube, residual, n, sample_size):
    """Reference calculation with latent counts, solely to check the published outputs."""
    global_cube = cube.sum(axis=0)
    h = int(global_cube[-1])
    odds, evens = [1, 2, 4, 7], [0, 3, 5, 6]
    lo = h - int(cube[:, odds].min(axis=1).sum())
    hi = h + int(cube[:, evens].min(axis=1).sum())
    yield "deterministic", (lo, hi, (lo + hi) / 2, h)
    estimates = []
    left, right = lo, hi
    for target in range(1, 4):
        cc = np.moveaxis(cube.reshape(-1, 2, 2, 2), target, -1).reshape(-1, 4, 2)
        m = cc.sum(axis=2)
        positives = cc[:, :, 1]
        total = m.sum(axis=0)
        v = np.array([inflation(int(t)) for t in total])
        q = np.array(SIGN) / (total * v)
        d = abs(q).sum()
        w = np.tile(q, (len(m), 1))
        complete = m.min(axis=1) > 0
        contrast = np.array(SIGN) / (m[complete] * v)
        w[complete] -= d * contrast / abs(contrast).sum(axis=1)[:, None]
        slope = (m * w**2).sum(axis=0) @ v
        residuals = positives - m * (positives.sum(axis=0) / total)
        estimate = h + (w * residuals).sum() / slope
        radius = sqrt(log(2 * 360 / 0.05) * (1 / slope - 1 / d) / 2)
        estimates.append(estimate)
        left, right = max(left, estimate - radius), min(right, estimate + radius)
    assert ceil(left - 1e-6) <= floor(right + 1e-6)
    yield "project", (ceil(left - 1e-6), floor(right + 1e-6), np.clip(np.mean(estimates), lo, hi), h)
    sample = global_cube - residual
    lo, hi = h - min(residual[odds]), h + min(residual[evens])
    # Product of signs is positive exactly on the odd-parity cells.
    estimate = h + (n * sample[odds].sum() / sample_size - global_cube[odds].sum()) / 4
    radius = sqrt(inflation(n) * n * (n - sample_size) * log(2 * 120 / 0.05) / (32 * sample_size))
    left, right = max(lo, ceil(estimate - radius - 1e-6)), min(hi, floor(estimate + radius + 1e-6))
    assert left <= right
    yield "sample", (left, right, np.clip(estimate, lo, hi), h)


def score_replay(x, records):
    n = len(x)
    lo, hi, pred, h = np.array(list(records.values())).T
    assert np.all((lo <= h) & (h <= hi))
    optimal = hit = upper_loss = certified = pinned = selected = 0
    alternatives = 1
    for a, b in combinations(range(10), 2):
        options = [i for i in range(10) if i not in (a, b)]
        for r in R:
            group = x[(2 * x[:, a] + x[:, b]) == r]
            observed = group[:, options].sum(axis=0)
            delta = np.array([records[tuple(sorted((a, b, i)))] for i in options])
            low, high, point = (observed + SIGN[r] * (delta[:, j] - delta[:, 3]) for j in range(3))
            if SIGN[r] < 0:
                low, high = high, low
            decision = np.round(point, 7).argmax()
            optimal += max(observed)
            hit += observed[decision]
            others = [max(np.delete(high, j)) for j in range(len(options))]
            upper_loss += max(0, others[decision] - low[decision])
            if any(low >= others):
                certified += len(group)
            if low[decision] >= others[decision]:
                selected += len(group)
            if any(low[j] >= others[j] and all(low[j] > high[:j]) for j in range(len(options))):
                pinned += len(group)
            alternatives *= int(sum(high >= max(low)))
    scale = n * 45
    return dict(
        width=np.mean(hi - lo) / n, rmse=np.sqrt(np.mean((pred - h) ** 2)) / n,
        singleton=np.mean(lo == hi), advised_certified=certified / scale,
        smallest_certified=pinned / scale, selected_certified=selected / scale,
        hit=hit / scale, oracle=optimal / scale, regret=(optimal - hit) / scale,
        regret_upper=upper_loss / scale, shortlist_bits=(alternatives - 1).bit_length(),
        exact_bits_with_flag=(alternatives - 1).bit_length() + 1, all_covered=1, conflict=0,
    )


def replay():
    here = Path(__file__).resolve().parent
    data = here.parents[2] / "artifacts/collaborative-memory/aggregation"
    with (here / "repeats.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    for ordinal in (2, 3):
        x = (np.load(data / f"jester-{ordinal}.npy") > 0).astype(np.int64)
        n = len(x)
        cells = np.array([
            np.bincount(2 * x[:, a] + x[:, b], minlength=4)
            for a, b in combinations(range(10), 2)
        ])
        assert cells.min() > 0
        for b in (8, 16, 32, 64, 128, 256, 512, 1024):
            lengths = [len(a) for a in np.array_split(x, n // b)]
            assert not np.any(np.all(gcd(*lengths) * cells % n == 0, axis=1))
        print("zero slope arithmetically impossible", ordinal, "all 45 pairs, all 8 designs")
    for ordinal, b, rep in ((2, 8, 0), (2, 64, 7), (2, 1024, 31),
                            (3, 16, 31), (3, 128, 0), (3, 512, 12)):
        x = (np.load(data / f"jester-{ordinal}.npy") > 0).astype(np.int64)
        n = len(x)
        x = np.random.default_rng([401598, ordinal, b, rep]).permutation(x)
        sizes = [len(a) for a in np.array_split(x, n // b)]
        budget = 55 * sum(ceil(log(w + 1, 2)) for w in sizes[1:])
        sample_size = min(n, budget // 10)
        blocks = 8 * np.repeat(np.arange(len(sizes)), sizes)
        methods = defaultdict(dict)
        for triple in combinations(range(10), 3):
            i, j, k = triple
            codes = 4 * x[:, i] + 2 * x[:, j] + x[:, k]
            cube = np.bincount(blocks + codes, minlength=8 * len(sizes)).reshape(-1, 8)
            residual = np.bincount(codes[sample_size:], minlength=8)
            for method, intervals in replay_intervals(cube, residual, n, sample_size):
                methods[method][triple] = intervals
        for method, records in methods.items():
            row, = [z for z in rows if z["method"] == method and
                    tuple(int(z[key]) for key in ("volume", "nominal", "rep")) == (ordinal, b, rep)]
            checks = score_replay(x, records)
            checks.update(available_bits=budget, sample_rows=sample_size)
            for key, value in checks.items():
                assert isclose(value, float(row[key]), abs_tol=1e-11), (method, key, value, row[key])
        print("verified", ordinal, b, rep, len(methods), "methods", len(checks), "fields")


if __name__ == "__main__":
    synthetic()
    if "--replay" in sys.argv:
        replay()
