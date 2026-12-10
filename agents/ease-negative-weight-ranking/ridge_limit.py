"""Construct the large-ridge direct and missing-pair two-hop scoring terms."""

import argparse
import json
from itertools import product

import numpy as np
from data import ART
from fit import temporary
from scipy import sparse
from scoring import Fold, components, load_fold, measure
from study import KS, METRICS, RESULTS, read_rows, write_rows


def construct(folder, gated=True):
    suffix = "missing" if gated else "all"
    path = folder / f"two-hop-{suffix}.npy"
    stats_path = folder / f"two-hop-{suffix}.json"
    if path.exists() and stats_path.exists():
        return path
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    full_catalog = x.shape[1]
    warm = x.getnnz(axis=0) > 0
    x = x[:, warm].astype(np.int64)
    freq = x.getnnz(axis=0)
    g = (x.T @ x).tocsr()
    g.setdiag(0)
    g.eliminate_zeros()
    # Store the two disjoint fields in one file. For the unrestricted two-hop
    # challenger, a separate co-occurrence matrix supplies all direct scores.
    n = len(freq)
    w = np.lib.format.open_memmap(temporary(path), mode="w+", dtype="f4", shape=(n, n))
    histogram = np.zeros(1, np.int64)
    direct_mass = 0.0
    for start in range(0, n, 192):
        stop = min(start + 192, n)
        first = g[start:stop].toarray()
        second = (g[start:stop] @ g).toarray()
        second[np.arange(stop - start), np.arange(start, stop)] = 0
        if gated:
            second[first > 0] = 0
        if second.max() >= 2**24 or first.max() >= 2**24:
            raise ValueError("Two-hop counts exceed the exact integer range of float32.")
        counts = np.bincount(second.ravel())
        if len(counts) > len(histogram):
            histogram = np.pad(histogram, (0, len(counts) - len(histogram)))
        histogram[: len(counts)] += counts
        direct_mass += first.sum(axis=0, dtype=np.float64) @ freq
        if gated:
            w[start:stop] = first - second
        else:
            w[start:stop] = -second
    histogram[0] = 0
    budget = full_catalog**2 - int(np.ceil(0.99 * (full_catalog**2 - 1)))
    direct_edges = int(g.nnz)
    if direct_edges >= budget:
        raise ValueError("The sparse limit requires all direct edges to fit.")
    slots = budget - direct_edges
    cumulative = histogram[::-1].cumsum()
    if cumulative[-1] <= slots:
        threshold = 0
        tied = np.empty(0, dtype=bool)
    else:
        pos = int(np.searchsorted(cumulative, slots))
        threshold = len(histogram) - 1 - pos
        higher = cumulative[pos - 1] if pos else 0
        tied = np.zeros(histogram[threshold], dtype=bool)
        rng = np.random.default_rng(58731)
        tied[rng.choice(len(tied), slots - higher, False)] = True
    cursor = 0
    mass = 0.0
    retained = 0
    for start in range(0, n, 192):
        block = w[start : start + 192]
        neg = np.maximum(-block, 0)
        if threshold:
            rows, cols = np.nonzero(neg == threshold)
            take = tied[cursor : cursor + len(rows)]
            cursor += len(rows)
            neg[neg <= threshold] = 0
            neg[rows[take], cols[take]] = threshold
        mass += neg.sum(axis=0, dtype=np.float64) @ freq
        retained += np.count_nonzero(neg)
        block[:] = np.maximum(block, 0) - neg
    assert cursor == len(tied) and retained <= slots
    scaling = direct_mass / mass
    for start in range(0, n, 192):
        block = w[start : start + 192]
        np.multiply(block, scaling, out=block, where=block < 0)
    w.flush()
    del w
    temporary(path).replace(path)
    stats_path.write_text(
        json.dumps(
            {
                "catalog": int(full_catalog),
                "warm_items": n,
                "direct": direct_edges,
                "two_hop": int(retained),
                "slots": int(budget),
                "tie_threshold": int(threshold),
                "tie_entries": len(tied),
                "retained_ties": int(tied.sum()),
                "scale": float(scaling),
            },
            indent=2,
        )
        + "\n"
    )
    return path


def run(name, stage, gated):
    folder = ART / name
    key = f"{name}-{'missing' if gated else 'all'}"
    result = RESULTS / "ridge-limit-validation" / f"{key}.csv"
    final = result.with_name(f"{key}-final.csv")
    if stage == "val" and final.exists():
        return
    path = construct(folder, gated)
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()

    def score(fold, pairs, ks):
        with components(folder, "full", 1, "p01", fold, weight_file=path) as c:
            if not gated:
                # The all-pairs ablation permits both path lengths on the same
                # pair. Preserve the direct score exactly for a fair comparison.
                graph = (x.T @ x).tocsr()
                graph.setdiag(0)
                graph.eliminate_zeros()
                for s in range(0, fold.h.shape[0], 64):
                    c.positive[s : s + 64] = (fold.h[s : s + 64] @ graph).toarray()
            return measure(c, fold, pairs, ks)

    if stage == "val":
        small = load_fold(folder, "val", 1024)
        grid = [-4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 4, 8]
        pairs = list(product(grid, repeat=2))
        values = score(small, pairs, [100])[:, :, 0, 0].mean(0)
        best = pairs[int(values.argmax())]

        def axis(z):
            step = 0.25 * max(0.5, abs(z))
            return [z - step, z, z + step]

        add = sorted(set(product(axis(best[0]), axis(best[1]))) - set(pairs))
        vv = score(small, add, [100])[:, :, 0, 0].mean(0)
        rows = [
            {"a": a, "b": b, "ndcg100": f"{v:.9f}", "n": len(small.sample)}
            for (a, b), v in zip(pairs + add, np.r_[values, vv])
        ]
        write_rows(result, rows)
        selected = sorted(rows, key=lambda r: -float(r["ndcg100"]))[:3]
        full = load_fold(folder, "val")
        others = np.setdiff1d(full.sample, small.sample)
        if len(others):
            idx = np.sort(np.random.default_rng(48791).choice(others, min(2048, len(others)), False))
            fold = Fold(*(m[idx] for m in (full.h, full.y, full.dislikes, full.known_dislikes)), idx)
            vals = score(fold, [(r["a"], r["b"]) for r in selected], [100])[:, :, 0, 0].mean(0)
            for r, v in zip(selected, vals):
                count = len(small.sample) + len(idx)
                r.update(
                    ndcg100=f"{(len(small.sample) * float(r['ndcg100']) + len(idx) * v) / count:.9f}",
                    n=count,
                )
        write_rows(final, selected)
    else:
        cfg = max(read_rows(final), key=lambda r: float(r["ndcg100"]))
        event = score(load_fold(folder, "test"), [(float(cfg["a"]), float(cfg["b"]))], KS)[:, 0]
        np.save(folder / f"events-ridge-limit-{key}.npy", event.astype(np.float32))
        write_rows(
            RESULTS / "ridge-limit-test" / f"{key}.csv",
            [
                dict(k=k, **{m: f"{v:.9f}" for m, v in zip(METRICS, means)})
                for k, means in zip(KS, event.mean(0))
            ],
        )
    print("ridge limit", stage, key, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    args = p.parse_args()
    for gated in (True, False):
        run(args.dataset, args.stage, gated)
