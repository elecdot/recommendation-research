"""Reproduce the independent reviewer's refined direct graph and check the city task."""

import argparse
from itertools import product

import numpy as np
from city import cities, cohort
from data import ART
from graph import metrics, restricted, walk
from scipy import sparse
from scoring import Fold, library, load_fold, rank_block
from study import KS, RESULTS, read_rows, write_rows
from summarize import contrast


def local_scores(fold, modal, city, graph):
    kernel = library()
    zero = np.zeros((1, 2), np.float32)
    out = np.empty(len(modal))
    for m in np.unique(modal):
        cols = np.flatnonzero(city == m)
        users = np.flatnonzero(modal == m)
        link = graph[:, cols]
        ks = np.asarray([min(100, len(cols))], np.int32)
        for start in range(0, len(users), 64):
            u = users[start : start + 64]
            p = (fold.h[u] @ link).toarray(order="C")
            labels = fold.y[u][:, cols].toarray().astype(np.int8)
            labels[fold.h[u][:, cols].nonzero()] = -2
            out[u] = rank_block(kernel, p, p, p, labels, zero, ks)[:, 0, 0, 0]
    return out


def run(stage):
    folder = ART / "yelp"
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    freq = x.getnnz(axis=0)
    city = cities()
    path = RESULTS / "direct-walk-choices.csv"
    if stage == "val":
        alphas = (0.3125, 0.375, 0.4375, 0.5, 0.5625, 0.625, 0.6875)
        betas = (0, 0.03125, 0.0625, 0.09375, 0.125, 0.1875)
        small = load_fold(folder, "val", 1024)
        full = load_fold(folder, "val")
        others = np.setdiff1d(full.sample, small.sample)
        ids = np.sort(np.random.default_rng(48791).choice(others, 2048, False))
        extra = Fold(*(g[ids] for g in (full.h, full.y, full.dislikes, full.known_dislikes)), ids)
        local, modal, _ = cohort(full, city)
        screen = {}
        local_values = {}
        for a in alphas:
            base = walk(x, a)
            for b in betas:
                g = restricted(base, freq, b, 0)
                screen[a, b] = metrics(small, g, None, [100])[:, 0, 0].mean()
                local_values[a, b] = local_scores(local, modal, city, g).mean()
        ranked = sorted(screen, key=lambda pair: (-screen[pair], pair))
        finals = set(ranked[:5]) | {(0.5, 0.0)}
        pooled = {}
        for a, b in sorted(finals):
            g = restricted(walk(x, a), freq, b, 0)
            v = metrics(extra, g, None, [100])[:, 0, 0].mean()
            pooled[a, b] = (len(small.sample) * screen[a, b] + len(ids) * v) / (
                len(small.sample) + len(ids)
            )
        write_rows(
            RESULTS / "direct-walk-validation.csv",
            [
                {
                    "alpha": a,
                    "beta": b,
                    "screen": screen[a, b],
                    "adjudicated": pooled.get((a, b), ""),
                    "local_validation": local_values[a, b],
                }
                for a, b in product(alphas, betas)
            ],
        )
        chosen = []
        for label, pool in [("global", pooled), ("local", local_values)]:
            a, b = max(pool, key=pool.get)
            chosen.append({"selection": label, "alpha": a, "beta": b, "ndcg100": pool[a, b]})
        write_rows(path, chosen)
    else:
        full = load_fold(folder, "test")
        local, modal, _ = cohort(full, city)
        original = np.load(folder / "events-yelp-full-p01.npz")["split"]
        city_results = np.load(folder / "events-city.npz")
        rows = []
        for cfg in read_rows(path):
            a, b = float(cfg["alpha"]), float(cfg["beta"])
            g = restricted(walk(x, a), freq, b, 0)
            if cfg["selection"] == "global":
                test = metrics(full, g, None, KS)
                for j, k in enumerate(KS):
                    rows.append(
                        dict(
                            selection="global",
                            candidates="all",
                            k=k,
                            comparison="direct_minus_split",
                            **contrast(test[:, j, 0], original[:, j, 0]),
                        )
                    )
                np.save(folder / "events-direct-refined.npy", test.astype(np.float32))
            local_graph = local_scores(local, modal, city, g)
            for other in ("global", "local"):
                rows.append(
                    dict(
                        selection=cfg["selection"],
                        candidates="city",
                        k=100,
                        comparison=f"direct_minus_{other}_split",
                        **contrast(local_graph, city_results[f"{other}-city-split"]),
                    )
                )
        write_rows(RESULTS / "direct-walk-test.csv", rows)
    print("refined direct graph", stage, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    run(p.parse_args().stage)
