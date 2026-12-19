"""Stress tests of score envelopes and top-five overlap in Complete Journey."""

import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

from all_pairs import H, Score, cohorts, requests, top, triple_counts

# Reuse only the partition, incidence builder and Gram decoder from the basket study.
sys.path.insert(0, str(Path("agents/collaborative-memory/basket").resolve()))
from grocery import GroceryHistory, decode
from recover import incidence


def partition(h, mode):
    blocks = h.weeks if mode.startswith("head_week") else h.groups
    limit = 5 if mode.endswith("_five") else 20 if mode.endswith("_twenty") else 1
    residuals, exact = [], []
    for block in blocks:
        full = not mode.startswith("head")
        rows = h.rows if full else h.head
        x = incidence([rows[i] for i in block], len(h.lookup) if full else H)
        g = (x.T @ x).tocsr()
        _, found, _ = decode(g, limit)
        recovered = [tuple(i for i in row if i < H) for row in found]
        y = incidence(recovered, H)
        r = (g[:H, :H] - y.T @ y).toarray()
        assert np.min(r) >= 0
        residuals.append(r)
        exact.extend(recovered)
    return residuals, incidence(exact, H)


def envelope(q, residuals, known):
    lower = known.copy()
    upper = known.copy()
    a, b = q.T
    for g in residuals:
        ab = g[a, b, None]
        ac, bc = g[a], g[b]
        upper += np.minimum(np.minimum(ac, bc), ab)
        lower += np.maximum.reduce((np.zeros_like(ac), ac+bc-np.diag(g),
                                    ab+ac-g[a, a, None], ab+bc-g[b, b, None]))
    return lower, upper


def joint_scores(offset, log, linear, lo, hi):
    # Concavity reduces the integer optimization to the endpoints and two neighbors.
    assert log > 0
    critical = np.full_like(linear, np.inf)
    np.divide(-log, linear, where=linear < 0, out=critical)
    critical = np.clip(critical-1, lo, hi)

    def at(t):
        return offset + (log*np.log1p(t) + linear*t)

    start, end = at(lo), at(hi)
    low = np.minimum(start, end)
    high = np.maximum.reduce((start, end, at(np.floor(critical)), at(np.ceil(critical))))
    return low, high


def differences(selected, reference):
    return (~(selected[:, :, None] == reference[:, None, :]).any(axis=2)).sum(axis=1)


def slots(low, high, selected):
    """Put every outsider at its upper endpoint and every insider at its lower."""
    ix = np.arange(len(low))[:, None], selected
    own = low[ix]
    cutoff = np.partition(-high, 5, axis=1)[:, 5]
    named = (own <= -cutoff[:, None]+1e-9).sum(axis=1)
    outside = high.copy()
    outside[ix] = -np.inf
    rivals = -np.sort(np.partition(-outside, 4, axis=1)[:, :5], axis=1)
    worst = (rivals+1e-9 >= np.sort(own, axis=1)).sum(axis=1)
    point = (low == high).all(axis=1)
    if point.any():
        exact = differences(selected[point], top(low[point])[:, 1:])
        named[point] = worst[point] = exact
    return named, worst


def check_small():
    # Include exact ties and arbitrary input lists, then enumerate all endpoint worlds.
    rng = np.random.default_rng(79007)
    choose = np.array(list(product((False, True), repeat=8)))
    for _ in range(100):
        low = rng.integers(-4, 4, (1, 8)).astype(float)
        high = low + rng.integers(0, 4, (1, 8))
        worlds = np.where(choose, low, high)
        for selected in (top(low)[:, 1:], rng.choice(8, size=(1, 5), replace=False)):
            named, worst = slots(low, high, selected)
            changed = differences(selected, top(worlds)[:, 1:])
            assert np.max(changed) <= worst[0] <= named[0]
    for first in range(10):
        for last in range(first, 15):
            slope = np.linspace(-1., 1., 401)
            low, high = joint_scores(0., .7, slope, first, last)
            t = np.arange(first, last+1)[:, None]
            scores = .7*np.log1p(t)+slope*t
            np.testing.assert_allclose(low, scores.min(axis=0), atol=1e-14)
            np.testing.assert_allclose(high, scores.max(axis=0), atol=1e-14)


def postings(x):
    xt = x.T.tocsr()
    return [set(xt[i].indices) for i in range(H)]


def verify(mode, history, qset, score, allx, labels, ref):
    residuals, exact = partition(history, mode)
    exact_rows = postings(exact)
    full_rows = postings(allx)
    values = []
    c = score.models[1]
    for j in range(0, len(qset), 192):
        q = qset[j:j+192]
        _, basis = score.base(q)
        lo, hi = envelope(q, residuals, triple_counts(exact, q, exact_rows))
        log, slope = score.params(q)
        first = basis + log*np.log1p(lo)
        last = basis + log*np.log1p(hi)
        a, b = q.T
        for k, denom in (("t_p", 1+history.g[a, b, None]),
                         ("t_weak", 1+np.minimum(history.g[a], history.g[b]))):
            first += c[k] * ((lo if c[k] > 0 else hi)/denom)
            last += c[k] * ((hi if c[k] > 0 else lo)/denom)
        old = top(first)[:, 1:]
        named, weak = slots(first, last, old)
        lower, upper = joint_scores(basis, log, slope, lo, hi)
        assert (first <= lower+1e-9).all() and (upper <= last+1e-9).all()
        fresh = top(lower)[:, 1:]
        _, tight = slots(lower, upper, fresh)
        _, fixed = slots(lower, upper, old)

        # Only after freezing both lists and the bounds, check actual triples and feedback.
        actual = triple_counts(allx, q, full_rows)
        assert (lo <= actual).all() and (actual <= hi).all()
        base = basis + (log*np.log1p(actual)+slope*actual)
        assert (lower <= base+1e-9).all() and (base <= upper+1e-9).all()
        truth = top(base)[:, 1:]
        assert (differences(old, truth) <= fixed).all()
        assert (fixed <= weak).all() and (weak <= named).all()
        assert (differences(fresh, truth) <= tight).all()
        outcomes = labels[j:j+192]
        base_hits, old_hits, new_hits = [
            np.take_along_axis(outcomes, chosen, axis=1).sum(1) for chosen in (truth, old, fresh)
        ]
        assert (np.abs(new_hits-base_hits) <= tight).all()
        values.append(np.column_stack((named, weak, fixed, tight, differences(old, truth),
                                       differences(fresh, truth), old_hits-base_hits, new_hits-base_hits)))
    v = np.concatenate(values)
    record = ref["t_"+mode]
    assert np.array_equal(v[:, 0], record[:, 3]) and np.array_equal(v[:, 4], record[:, 5])
    assert np.array_equal(np.abs(v[:, 6]), record[:, 7])
    weight = ref["info"][:, 0]
    print(mode, "bounds, replacements, signed deltas", np.average(v, axis=0, weights=weight)/5,
          "certification", np.average(v[:, :4] == 0, axis=0, weights=weight), flush=True)
    if mode == "month_five":
        error = sum(Fraction(int(i), 5*round(1/w)) for i, w in zip(v[:, 0], weight))
        print("original exact bound", error/round(weight.sum()))


if __name__ == "__main__":
    check_small()
    source, targets, models, path, _ = next(cohorts(True))
    hist = GroceryHistory(source)
    x, truth, _, orders, contexts, index, sample = requests(source, targets)
    assert np.array_equal(hist.g, (x.T @ x).toarray())
    score = Score(hist.g, models)
    with np.load(path) as reference:
        for mode in ("head", "head_five", "head_twenty", "head_week_five", "month_five"):
            verify(mode, hist, contexts[index[sample]], score, x, truth[orders[sample]], reference)
