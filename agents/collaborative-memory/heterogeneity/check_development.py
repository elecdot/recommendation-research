"""Independent reconstruction of the Jester development CSVs. No individual output.

Read only the frozen first volume and the two aggregate result files. The study
program, its estimators and its tail routines are deliberately not imported.
"""
import csv
import hashlib
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import ceil, isclose, log, log1p, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import bdtr


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "artifacts/collaborative-memory/aggregation/jester-1.npy"
SHA = "b2070531870e11f441012c533affb9d47f51199429a3997e6334dba146400fea"
N, R = 16384, 8569
PAIR = list(combinations(range(10), 2))
I, J = np.array(PAIR).T
TRIPLES = list(combinations(range(10), 3))
IDX = np.array([(a, b, c, *(10+PAIR.index(p) for p in combinations((a, b, c), 2)))
                for a, b, c in TRIPLES]).T
PARITY = np.array([1, -1, -1, 1])
THRESHOLDS = {2: 2, 4: 4, 8: 5, 16: 7, 32: 10, 64: 13}


def features(x):
    return np.column_stack((x, x[:, I]*x[:, J]))


def maxent(target):
    """Full Newton iterations in 0/1 coordinates, matching 55 moments."""
    x = np.array(list(product((0, 1), repeat=10)))
    design = features(x).astype(float)
    params = np.zeros(55)
    for _ in range(30):
        logp = design @ params
        p = np.exp(logp - logp.max())
        p /= p.sum()
        fitted = p @ design
        delta = target - fitted
        if abs(delta).max() < 1e-13:
            a, b, c = np.array(TRIPLES).T
            print("ME10 max absolute binary moment error", abs(delta).max())
            return p @ (x[:, a]*x[:, b]*x[:, c])
        z = design - fitted
        params += np.linalg.solve((z.T*p) @ z, delta)
    raise AssertionError("Newton iteration failed")


def hist(x):
    # Direct counts for each of the eight cells. Keep only aggregate tables.
    return np.array([np.bincount(4*x[:, a]+2*x[:, b]+x[:, c], minlength=8)
                     for a, b, c in TRIPLES]).reshape(-1, 4, 2)


def ranges(totals, size):
    """Feasible counts of 111 given integer marginal totals."""
    a, b, c, ab, ac, bc = totals
    lo = np.maximum.reduce((np.zeros_like(a), ab+ac-a, ab+bc-b, ac+bc-c))
    hi = np.minimum.reduce((ab, ac, bc, size-a-b-c+ab+ac+bc))
    assert np.all(lo <= hi)
    return lo, hi


def conversion(m):
    """T = offset + 8 h. h is the mass of 111, computed separately."""
    a, b, c, ab, ac, bc = m
    offset = 2*(a+b+c) - 4*(ab+ac+bc) - 1
    mass = np.stack((1-a-b+ab, b-ab, a-ab, ab), axis=-1)
    positive0 = np.stack((c-ac-bc, bc, ac, 0*c), axis=-1)
    return offset, mass, 2*positive0-mass


def small():
    # Enumerate all unordered samples of sizes 1..5 on three signs.
    states = np.array(list(product((0, 1), repeat=3)))
    a, b, c = states.T
    design = np.column_stack((a, b, c, a*b, a*c, b*c))
    for n in range(1, 6):
        tables = {}
        for sample in combinations_with_replacement(range(8), n):
            m = design[list(sample)].sum(axis=0)
            h = sample.count(7)
            tables.setdefault(tuple(m), set()).add(h)
            direct = np.bincount(sample, minlength=8).reshape(4, 2)
            offset, mass, j = conversion(m/n)
            delta = direct[:, 1] - direct[:, 0]
            assert np.allclose(n*mass, direct.sum(axis=1))
            assert np.allclose(n*j+2*h*PARITY, delta)
            assert abs(n*offset+8*h-PARITY @ delta) < 1e-12
        for counts, possible in tables.items():
            lower, upper = ranges(np.array(counts), n)
            assert set(range(lower, upper+1)) == possible
            if n <= 2:
                assert lower == upper
    # A random group has the uniform subset law. Linearity gives the
    # expectation of the aggregate without enumerating entire partitions.
    files = np.array(list(combinations_with_replacement(range(8), 6)))
    data = design[files]
    m = data.mean(axis=1).T
    h = (files == 7).mean(axis=1)
    t = conversion(m)[0]+8*h
    for n in (2, 3):
        totals = np.array([data[:, g].sum(axis=1) for g in combinations(range(6), n)]).T
        assert np.max(abs(quadratic(totals, n, m, False, 6)-h)) < 1e-14
        assert np.max(abs(quadratic(totals, n, m, True, 6)-t)) < 1e-14


def convex(y):
    """Greedily choose the furthest endpoint of the lowest-slope chord."""
    x = np.linspace(0, 1, len(y))
    idx = [0]
    while idx[-1] < len(y)-1:
        i = idx[-1]
        slopes = (y[i+1:] - y[i]) / (x[i+1:] - x[i])
        idx.append(len(y)-1 - np.argmin(slopes[::-1]))
    assert np.all(np.diff(y[idx]) >= 0)
    return x[idx], y[idx]


def hulls(n, k):
    prob = np.array([1.])
    tails = []
    for h in range(n+1):
        tails.append(prob[abs(2*np.arange(h+1)-h) >= k].sum())
        prob = np.convolve(prob, [.5, .5])
    coeff = np.array(tails)
    base = convex(coeff)
    # Repeated one-degree Bernstein elevation, independent of hypergeometric sums.
    for d in range(n+1, 1025):
        z = np.arange(1, d)/d
        coeff = np.r_[coeff[0], z*coeff[:-1]+(1-z)*coeff[1:], coeff[-1]]
    elevated = convex(coeff)
    for rate in np.arange(1025)/1024:
        walk = np.array([1.])
        for _ in range(n):
            walk = np.convolve(walk, [rate/2, 1-rate, rate/2])
        truth = 2*walk[:n-k+1].sum()
        weak = np.interp(rate, *base)
        strong = np.interp(rate, *elevated)
        assert weak <= strong+2e-14 and strong <= truth+2e-14
        if k == n:
            assert abs(truth-2*(rate/2)**n) < 2e-14
    return base, elevated


@cache
def upper_binomial(h, B, error):
    if h == B:
        return 1.
    return brentq(lambda p: bdtr(h, B, p)-error, 0., 1., xtol=1e-15)


@cache
def upper_square(total, n, B, error):
    x = total/(B*n*n)
    if x == 1:
        return 1.
    if x == 0:
        return 1-error**(1/B)

    def residual(p):
        return x*log(x/p) + (1-x)*log((1-x)/(1-p)) + log(error)/B

    if residual(1.-1e-16) <= 0:
        return 1.
    return brentq(residual, x, 1.-1e-16, xtol=1e-15)


def reconstruct(groups, n, m, k, envelopes, family):
    B = N//n
    error = .025/(240 if family else 2)
    w = sqrt(2*log((110 if family else 12)/.025)/B) + 1e-9
    offset, _, _ = conversion(m)
    low, high = ranges(m, 1)
    left = np.maximum(-1., offset+8*low-6*w)
    right = np.minimum(1., offset+8*high+6*w)
    intervals = {"pooled": (left, right, 0)}
    a, b, c, ab, ac, bc = groups
    same = n-b-c+2*bc
    ds = (a-same, a+same-n)
    hits, squares = [], []
    for d in ds:
        hits.append([upper_binomial(int(h), B, error) for h in (abs(d) >= k).sum(axis=1)])
        squares.append([upper_square(int(s), n, B, error) for s in (d*d).sum(axis=1)])
    bound = np.minimum(np.array(hits)+1e-12, 1)
    for name, (x, y) in zip(("tail", "elevated"), envelopes):
        if name == "elevated" and k == n:
            inv = 2*(bound/2)**(1/n)
        else:
            inv = np.interp(bound, y, x)
        u, v = np.minimum(1, inv+1e-9)
        intervals[name] = (1-2*u, 2*v-1, 240*B.bit_length())
    u, v = n*(np.array(squares)+1e-9)
    intervals["square"] = (1-2*u, 2*v-1, 240*(N*n).bit_length())
    lo, hi = ranges(groups, n)
    eps = sqrt(2*log(1/error)/B)+1e-9
    intervals["groups"] = (offset+8*lo.sum(axis=1)/N-eps,
                           offset+8*hi.sum(axis=1)/N+eps, 240*N.bit_length())
    for name, (a, b, bits) in intervals.items():
        lower, upper = np.maximum(left, a), np.minimum(right, b)
        assert np.all(lower <= upper)  # Observed files have no conflict.
        yield name, bits, lower, upper, w


def tag(groups, n, m):
    # Expand the central product in terms of the proposed stored integers.
    x, y, z, *_ = groups
    a, b, c, ab, ac, bc = m
    q = sum(v*(s*t).sum(axis=1) for v, s, t in ((a, y, z), (b, x, z), (c, x, y)))
    cubic = (x*y*z).sum(axis=1) - n*q + 2*N*n*n*a*b*c
    correction = (N-n)*(N-2*n)/((N-1)*(N-2))
    return cubic/(N*correction) + a*bc+b*ac+c*ab-2*a*b*c


def signs(counts, size):
    x, y, z, xy, xz, yz = counts
    return (2*x-size, 2*y-size, 2*z-size, 4*xy-2*(x+y)+size,
            4*xz-2*(x+z)+size, 4*yz-2*(y+z)+size)


def quadratic(groups, n, m, signed, size=N):
    """Post hoc point estimate from three within-group cross-products."""
    x, y, z, xy, xz, yz = signs(groups, n) if signed else groups
    a, b, c, ab, ac, bc = signs(m, 1) if signed else m
    raw = x*yz + y*xz + z*xy
    if signed and n % 2 == 0:
        assert np.all(raw % 4 == 0)
    q = a*bc+b*ac+c*ab
    return (q + (raw.mean(axis=1)/n-n*q)*(size-1)/(size-n))/3


def exploratory(groups, n, m):
    lo, hi = ranges(groups, n)
    midpoint = (lo+hi).sum(axis=1)/(2*N)
    # The feasible parity-positive counts on a group differ by multiples
    # of four, so their midpoint can use the same count code as full.
    offset = conversion(m)[0]
    code = N*(1+offset+8*midpoint)/2
    assert np.all((code == np.rint(code)) & (code >= 0) & (code <= N))
    h = quadratic(groups, n, m, False)
    t = quadratic(groups, n, m, True)
    # The difference between the two estimates is precisely the error of
    # re-estimating the three already known pair moments by cross-products.
    x, y, z, *_ = signs(groups, n)
    a, b, c, ab, ac, bc = signs(m, 1)
    q = a*b + a*c + b*c
    raw = (x*y+x*z+y*z).sum(axis=1)/N
    error = q + (raw-n*q)*(N-1)/(N-n) - (ab+ac+bc)
    assert np.max(abs(offset+8*h-t-2*error/3)) < 1e-12
    yield "binary", 120*(3*N*n).bit_length(), h
    yield "sign", 120*(3*N*n//2).bit_length(), (t-offset)/8
    yield "midpoint", 120*N.bit_length(), midpoint


def point(h, formula):
    offset, _, j = formula
    return (np.where(offset+8*h >= -1e-10, 1, -1),
            np.where(j+2*h[:, None]*PARITY >= -1e-10, 1, -1))


def certificates(lo, hi, w, formula):
    offset, mass, j = formula
    center = j + ((lo+hi)/2-offset)[:, None]*PARITY/4
    radius = (hi-lo)[:, None]/8 + 3*w/4
    return (np.sign(lo+hi)*(lo*hi > 0),
            np.sign(center)*(abs(center) > radius)*(mass > 3*w/4))


def score(pred, ref, table):
    d, c = pred
    old, base = ref
    mass = table.sum(axis=2)
    gap = table[:, :, 1] - table[:, :, 0]
    net = gap @ PARITY
    choose = np.where(d, d, old)
    act = np.where(c, c, base)
    count = len(TRIPLES)*R

    def wins(action):
        return np.where(action > 0, table[:, :, 1], table[:, :, 0]).sum()

    return dict(decided=np.count_nonzero(d), against_eval=(d*net < 0).sum(),
                correct_strict=(d*net > 0).sum(), changes=(choose != old).sum(),
                gain_1k=1000*(wins(choose[:, None]*PARITY)-wins(old[:, None]*PARITY))/count,
                cells=np.count_nonzero(c), cell_mass=mass[c != 0].sum()/count,
                contrary_cells=(c*gap < 0).sum(), contrary_mass=mass[c*gap < 0].sum()/count,
                changed_cells=(act != base).sum(), request_changes=mass[act != base].sum()/count,
                hit=wins(act)/count, conditional_gain_1k=1000*(wins(act)-wins(base))/count)


def fixed_file(ref, full, test):
    gap = test[:, :, 1]-test[:, :, 0]
    oracle = (np.where(gap @ PARITY >= 0, 1, -1), np.where(gap >= 0, 1, -1))
    print("Global and conditional hits out of", R*len(TRIPLES))
    for label, (d, c) in (("ME10", ref), ("full", full), ("hindsight", oracle)):
        hits = [np.where(pred > 0, test[:, :, 1], test[:, :, 0]).sum()
                for pred in (d[:, None]*PARITY, c)]
        print(label, *hits)
    ceiling = score(oracle, ref, test)
    print("Global and conditional headroom per 1k",
          ceiling["gain_1k"], ceiling["conditional_gain_1k"])


def summaries(rows):
    for mode in ("per", "family"):
        data = [row for (_, _, regime, _), row in rows.items() if regime == mode]
        cols = ("decided", "against_eval", "changes", "cells", "contrary_cells",
                "changed_cells", "train_covered", "eval_covered")
        print(mode, "totals over", len(data), "rows",
              {key: int(sum(row[key] for row in data)) for key in cols})
    for key, row in rows.items():
        if key[2] != "point" and row["against_eval"]:
            print("Disagrees with file winner", key, "changes", row["changes"],
                  "gain per 1k", row["gain_1k"])


def compare(rows, filename):
    with (HERE/filename).open() as stream:
        records = list(csv.DictReader(stream))
    assert len(records) == len(rows)
    for row in records:
        key = int(row["n"]), int(row.get("rep", -1)), row["regime"], row["method"]
        expected = rows.pop(key)
        assert row.keys() - {"n", "rep", "regime", "method"} == expected.keys()
        for name, value in expected.items():
            if value == "":
                assert row[name] == ""
            else:
                assert isclose(float(row[name]), value, abs_tol=2e-11, rel_tol=6e-12), (
                    key, name, row[name], value)
    assert not rows
    print(filename, len(records), "rows checked")


def main():
    small()
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == SHA
    ratings = np.load(DATA, allow_pickle=False)
    assert ratings.shape == (N+R, 10) and np.all(abs(ratings) <= 10)
    x = (ratings[np.random.default_rng(20261201).permutation(N+R)] > 0).astype(np.int32)
    train, test = hist(x[:N]), hist(x[N:])
    samples = features(x[:N])
    target = samples.mean(axis=0)
    m = target[IDX]
    formula = conversion(m)
    fitted = maxent(target)
    ref = point(fitted, formula)
    actual = train[:, 3, 1]/N
    t = formula[0]+8*actual
    np.testing.assert_array_equal(t, (train[:, :, 1]-train[:, :, 0]) @ PARITY/N)
    v = (test[:, :, 1]-test[:, :, 0]) @ PARITY/R
    fixed_file(ref, point(actual, formula), test)
    print("Post hoc point controls. Each gain per 1k is followed by",
          "the number of positive, zero, negative replicates.")
    print("n method extra_bits global (+,0,-) conditional (+,0,-) hit")
    rows, means = {}, {}
    for n, k in THRESHOLDS.items():
        B = N//n
        assert k == min(n, ceil(max(1.6, log1p(min(n, B))**.25)*sqrt(n)))
        envelopes = hulls(n, k)
        results = {}
        for rep in range(16):
            order = np.random.default_rng([981315, n, rep]).permutation(N)
            bins = samples[order].reshape(B, n, 55).sum(axis=1, dtype=np.int32)
            assert np.array_equal(bins.sum(axis=0), target*N)
            groups = bins.T[IDX]
            if n == 2:
                lower, upper = ranges(groups, n)
                assert np.array_equal(lower, upper) and np.all(lower.sum(axis=1) == N*actual)
            for name, cost, h in exploratory(groups, n, m):
                result = score(point(h, formula), ref, test)
                results.setdefault((name, cost), []).append(result)
            info = dict(B=B, threshold=k, pooled_bits=55*N.bit_length())
            bits = 120*(N*n*n).bit_length()+45*(N*n).bit_length()
            for name, cost, h in (("ME10", 0, fitted), ("full", 120*N.bit_length(), actual),
                                  ("homogeneous", bits, tag(groups, n, m))):
                rows[n, rep, "point", name] = dict(
                    **info, extra_bits=cost, **score(point(h, formula), ref, test),
                    conflicts="", width="", train_covered="", eval_covered="")
            for mode in ("per", "family"):
                for name, cost, lo, hi, w in reconstruct(groups, n, m, k, envelopes, mode == "family"):
                    rows[n, rep, mode, name] = dict(
                        **info, extra_bits=cost, **score(certificates(lo, hi, w, formula), ref, test),
                        conflicts=0, width=(hi-lo).mean(), train_covered=((lo <= t) & (t <= hi)).sum(),
                        eval_covered=((lo <= v) & (v <= hi)).sum())
        for (name, cost), scores in results.items():
            out = []
            for key in ("gain_1k", "conditional_gain_1k"):
                vals = np.array([s[key] for s in scores])
                out += [f"{vals.mean():.9f}", tuple(int((np.sign(vals) == i).sum()) for i in (1,0,-1))]
            print(n, name, cost, *out, f"{np.mean([s['hit'] for s in scores]):.9f}")
    for (n, rep, regime, name), row in rows.items():
        if rep == 0:
            means[n, -1, regime, name] = {
                col: "" if value == "" else np.mean([rows[n, i, regime, name][col] for i in range(16)])
                for col, value in row.items()}
    summaries(rows)
    compare(rows, "development-repeats.csv")
    compare(means, "development.csv")


if __name__ == "__main__":
    main()
