"""Nonlinear ranking changes along residual projections and the finite-ridge identity."""

import numpy as np
from attribution import marginal
from common import OUT, save_arrays, yelp_cohorts
from context import context, features
from metrics import paired, rank
from study import write_rows
from supplement import make
from worlds import WORK

RESOLUTION = ("N-D", "A-N", "Q-A", "M-Q")
STATIONARY = ("minus_D", "P-U", "UP", "minus_UM", "pruning_error")


def split_game(base, y, beta, parts, anchors):
    """Set nested switches to their native-order scores to remove rounding discrepancies."""
    total = sum(parts)
    np.testing.assert_allclose(total, anchors[(1 << len(parts)) - 1], atol=2e-6, rtol=1e-5)
    outcomes = []
    for mask in range(1 << len(parts)):
        if mask == 0:
            score = base
        else:
            change = anchors.get(mask)
            if change is None:
                change = sum(a for i, a in enumerate(parts) if mask & (1 << i))
            score = base + np.float32(beta) * change
        outcomes.append(rank(score, y, (100,))[:, 0])
    return np.stack(outcomes)


def aggregate(events, names, label):
    parts = marginal(events, names)
    rows = []
    forward = []
    reverse = []
    for i, key in enumerate(names):
        low = (1 << i) - 1
        high = low | (1 << i)
        direct = events[high] - events[low]
        back = events[~low] - events[~high]
        forward.append(direct)
        reverse.append(back)
        for mode, v in (("forward", direct), ("reverse", back), ("all_orders", parts[key])):
            rows.append(dict(game=label, path=mode, component=key, **paired(v)))
    for path in [forward, reverse]:
        np.testing.assert_allclose(sum(path), events[-1] - events[0], rtol=0, atol=1e-15)
    return rows


def resolution(ctx, fold, beta):
    n = ctx.null()
    a = make(ctx, "cell", None)
    q = make(ctx, "group:exact", None)
    events = []
    for h, y, p, e, d, m, base in features(ctx, fold):
        cell, avg, ref = a.score(h), q.score(h), n.score(h)
        levels = [ref - d, cell - ref, avg - cell, m - avg]
        events.append(
            split_game(base, y, beta, levels, {1: ref - d, 3: cell - d, 7: avg - d, 15: m - d})
        )
    return np.concatenate(events, axis=1)


def normalized_direct(ctx):
    """Training only. A source-frequency ridge preconditioner, with no diagonal."""
    x = ctx.encoder.x
    gram = (x.T @ x).tocsr()
    gram.setdiag(0)
    gram.eliminate_zeros()
    u = gram.multiply((1 / (ctx.sc.freq + 256))[:, None]).astype(np.float32).tocsr()
    u.sort_indices()
    return u


def expansion(sc, u, h, p, m):
    first = (h @ u).tocsr()
    first.sort_indices()
    gap = p - first.toarray()
    up = (first @ sc.positive).toarray()
    minus_um = -(first @ sc.negative).toarray()
    pruning = m - (gap + up + minus_um)
    return gap, up, minus_um, pruning


def finite(ctx, fold, beta):
    u = normalized_direct(ctx)
    events = []
    for h, y, p, e, d, m, base in features(ctx, fold):
        parts = [-d, *expansion(ctx.sc, u, h, p, m)]
        events.append(split_game(base, y, beta, parts, {31: m - d}))
    return np.concatenate(events, axis=1)


def main():
    ctx = context("yelp")
    fold = yelp_cohorts()[1]
    folder = WORK / "0"
    a = resolution(ctx, fold, 1.75)
    b = finite(ctx, fold, 1.75)
    with np.load(folder / "events-pilot.npz") as f:
        for i, label in [(0, "off"), (1, "N"), (3, "A"), (7, "Q"), (15, "M")]:
            np.testing.assert_allclose(a[i], f["fixed_" + label][:, 1], atol=1e-13, rtol=0)
    np.testing.assert_array_equal(a[[0, -1]], b[[0, -1]])
    rows = aggregate(a, RESOLUTION, "resolution") + aggregate(b, STATIONARY, "stationarity")
    write_rows(OUT / "development/paths.csv", rows)
    save_arrays(folder / "paths.npz", resolution=a, stationarity=b)
    print([(r["component"], round(r["delta"], 7)) for r in rows if r["path"] == "all_orders"])


if __name__ == "__main__":
    main()
