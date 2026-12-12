"""Numerical comparisons for paired ranking and conditional simulation frequencies."""

from functools import cache

import numpy as np
from common import KS
from range_rank import block, kernel, plan
from scipy.stats import beta, t
from scoring import library, rank_block


def paired(left, right=0.0, comparisons=1):
    x = np.asarray(left, float)
    y = np.broadcast_to(right, x.shape)
    diff = x - y
    se = diff.std(ddof=1) / np.sqrt(len(diff))
    mean = diff.mean()
    z = t.ppf(1 - 0.025 / comparisons, len(diff) - 1)
    return {
        "n": len(diff),
        "left": float(x.mean()),
        "right": float(y.mean()),
        "delta": float(mean),
        "lo": float(mean - z * se),
        "hi": float(mean + z * se),
        "se": float(se),
        "improved": int((diff > 1e-12).sum()),
        "worse": int((diff < -1e-12).sum()),
    }


def binomial(hits, n):
    def interval(tail):
        return (
            float(beta.ppf(tail, hits, n - hits + 1)) if hits else 0.0,
            float(beta.ppf(1 - tail, hits + 1, n - hits)) if hits < n else 1.0,
        )

    lo, hi = interval(0.025)
    one_lo, one_hi = interval(0.05)
    return {
        "hits": int(hits),
        "trials": n,
        "lower": lo,
        "upper": hi,
        "lower_one": one_lo,
        "upper_one": one_hi,
    }


@cache
def ranker():
    return library()


@cache
def grid_kernel():
    return kernel()


def rank(scores, labels, ks=KS):
    """User NDCG using the shared full-catalog kernel and the input mask in labels."""
    scores = np.asarray(scores, order="C", dtype=np.float32)
    assert scores.shape == labels.shape and labels.dtype == np.int8 and labels.flags.c_contiguous
    assert np.all(np.isfinite(scores)) and scores.shape[1] > max(ks)
    out = rank_block(
        ranker(),
        scores,
        scores,
        scores,
        labels,
        np.zeros((1, 2), np.float32),
        np.array(ks, np.int32),
    )
    return out[:, 0, :, 0]


def sweep(base, feature, grid, labels, ks=(100,)):
    """All slopes share the same intercept and native units."""
    x = np.ascontiguousarray(base, dtype=np.float32)
    y = np.ascontiguousarray(feature, dtype=np.float32)
    args = plan([(0.0, 0.0, b) for b in grid])
    assert max(ks) < x.shape[1]
    return block(grid_kernel(), args, (x, x, x, y, labels), ks, False)[0]


def effect_rows(events, contrasts, ks=KS, **fields):
    return [
        {**fields, "contrast": name, "k": k, **paired(events[left][:, j], events[right][:, j])}
        for name, left, right in contrasts
        for j, k in enumerate(ks)
    ]


def make_events(names, users, ks=KS):
    return {name: np.empty((users, len(ks))) for name in names}


def stable_top(scores, labels, k=100):
    """Exact full-catalog tie handling for score attribution."""
    ids = np.flatnonzero(labels != -2)
    values = scores[ids]
    cutoff = np.partition(values, len(ids) - k)[-k]
    selected = np.concatenate(
        (ids[values > cutoff], ids[values == cutoff][: k - np.count_nonzero(values > cutoff)])
    )
    return selected[np.lexsort((selected, -scores[selected]))]
