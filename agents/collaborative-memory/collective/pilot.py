"""Forecast decisions after simultaneous truncation. Read only a prior training split."""

from __future__ import annotations

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "artifacts/ease-negative-weights/ml-1m/fit-full.npz"
DIGEST = "32a62ce78a94a8eb7f2137f7004a2d2663f414afec51fdfe5521d1c562c48ea4"
SEED = 20261219
CAPS = range(8, 129, 8)


def split():
    with SOURCE.open("rb") as handle:
        assert hashlib.file_digest(handle, "sha256").hexdigest() == DIGEST
    x = sparse.load_npz(SOURCE).astype(np.int32)
    assert x.shape == (4434, 3482) and x.nnz == 425890
    rng = np.random.default_rng(SEED)
    users = rng.permutation(x.shape[0])
    fit = x[users[:3000]]
    warm = fit.getnnz(axis=0) != 0
    fit = fit[:, warm].tocsr()
    other = x[users[3000:]][:, warm].tocsr()
    other = other[other.getnnz(axis=1) >= 3]
    query = np.stack([rng.choice(row.indices, 2, replace=False) for row in other])
    targets = other.toarray().astype(bool)
    targets[np.arange(len(query))[:, None], query] = False
    return fit, query, targets


def ranks(fit, priority):
    # Sort only within each user's row. The priority is frozen before any intervention.
    users, items = fit.nonzero()
    order = np.lexsort((priority[items], users))
    users, items = users[order], items[order]
    position = np.arange(len(users)) - fit.indptr[users]
    return users, items, position


def winner_gap(scores, query):
    rows = np.arange(len(query))
    scores[rows[:, None], query] = -1
    winner = scores.argmax(axis=1)
    top = scores[rows, winner]
    scores[rows, winner] = -1
    runner = scores.max(axis=1)
    return winner, top, top - runner


def forecast(gram, query, later_a, later_b, fraction):
    # Both endpoints survive iff the lower-priority endpoint survives.
    scores = gram[query[:, 0]] * fraction[later_a]
    scores += gram[query[:, 1]] * fraction[later_b]
    scores[np.arange(len(query))[:, None], query] = -1
    return scores.argmax(axis=1)


def compare(fit, query, targets):
    n, d = fit.shape
    gram = (fit.T @ fit).toarray()
    freq = gram.diagonal()
    rows = np.arange(len(query))
    a, b = query.T
    orig, orig_top, orig_gap = winner_gap(gram[a] + gram[b], query)
    # Each one-user change can lower any additive two-seed score by at most two.
    safe = orig_gap > 2
    hit = targets[rows, orig]
    anchors, inverse = np.unique(query, return_inverse=True)
    qa, qb = inverse.reshape(query.shape).T
    for label, order in [
        ("popular", np.argsort(-freq, kind="stable")),
        ("rare", np.argsort(freq, kind="stable")),
        ("common_random", np.random.default_rng(SEED + 1).permutation(d)),
    ]:
        priority = np.argsort(order)
        users, items, position = ranks(fit, priority)

        def count(ids, weights):
            return np.bincount(ids, weights=weights, minlength=d)

        mass = count(items, position).astype(np.int64)
        from_gram = np.where(priority[:, None] > priority, gram, 0).sum(axis=1)
        np.testing.assert_array_equal(mass, from_gram)

        def later(seeds):
            return np.where(priority[seeds, None] > priority, seeds[:, None], np.arange(d))

        later_a, later_b = later(a), later(b)
        records, paths, groups = [], [], []
        for idx, k in enumerate(CAPS):
            keep = position < k
            retained = items[keep]
            clipped = sparse.csr_matrix(
                (np.ones(len(retained), np.int32), (users[keep], retained)), shape=(n, d)
            )
            actual = (clipped[:, anchors].T @ clipped).toarray()
            new, top, gap = winner_gap(actual[qa] + actual[qb], query)
            positive = top > 0
            robust = positive & (20 * gap >= 2 * top - gap)
            switch = orig != new
            harmed = hit & ~targets[rows, new]
            helped = ~hit & targets[rows, new]
            group = safe & robust
            if idx % 4 == 0:
                checkpoint = new.copy()
            paths.append(switch)
            groups.append(group)
            # The bound and smooth approximation use G only. The last two
            # estimates use the per-item histogram of ranks among users.
            ratio = (k - 1) * freq / np.maximum(1, mass)
            weight = count(retained, position[keep]) / np.maximum(1, mass)
            unweighted = count(retained, None) / freq
            result = {
                "order": label,
                "k": k,
                "items": d,
                "train_nnz": fit.nnz,
                "kept": len(retained),
                "queries": len(query),
                "old_positive": (orig_top > 0).sum(),
                "old_hits": hit.sum(),
                "safe": safe.sum(),
                "positive": positive.sum(),
                "changed": switch.sum(),
                "safe_changed": (safe & switch).sum(),
                "safe_positive_changed": (safe & positive & switch).sum(),
                "safe_robust": group.sum(),
                "safe_robust_changed": (group & switch).sum(),
                "lost": harmed.sum(),
                "gained": helped.sum(),
                "safe_robust_lost": (group & harmed).sum(),
                "safe_robust_gained": (group & helped).sum(),
            }
            for name, factor in [
                ("keep", None),
                ("checkpoint", None),
                ("bound", np.minimum(1.0, ratio)),
                ("exponential", 1 - (1 + ratio) * np.exp(-ratio)),
                ("item", unweighted),
                ("edge", weight),
            ]:
                if name == "keep":
                    pred = orig
                elif name == "checkpoint":
                    pred = checkpoint
                else:
                    pred = forecast(gram, query, later_a, later_b, factor)
                wrong_change = (pred != orig) != switch
                result[name + "_wrong_top"] = (pred != new).sum()
                result[name + "_wrong_change"] = wrong_change.sum()
                result[name + "_sr_wrong_top"] = (group & (pred != new)).sum()
                result[name + "_sr_wrong_change"] = (group & wrong_change).sum()
            records.append(result)
        # An offline encoder may see all historical rows, but no future outcomes.
        # The definitions below apply to every possible two-item input.
        path = np.asarray(paths)
        block = path.reshape(-1, 4, len(query))
        majority = np.repeat(block.sum(axis=1) > 2, 4, axis=0)
        # The optimal threshold marks a prefix of budgets as changed.
        cost = np.vstack([np.zeros(len(query), int), np.cumsum(1 - 2 * path, axis=0)])
        threshold = np.arange(len(CAPS))[:, None] < cost.argmin(axis=0)
        for idx, result in enumerate(records):
            result["nonmonotone_users"] = np.any(~path[:-1] & path[1:], axis=0).sum()
            for name, pred in [("majority", majority), ("threshold", threshold)]:
                wrong = pred[idx] != path[idx]
                result[name + "_wrong_change"] = wrong.sum()
                result[name + "_sr_wrong_change"] = (groups[idx] & wrong).sum()
            yield result


def main():
    writer = None
    for row in compare(*split()):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
