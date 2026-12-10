"""Independent three-step graph baseline and popularity under the same ranking metric."""

import argparse

import numpy as np
from data import ART
from scipy import sparse
from scoring import library, load_fold, rank_block
from study import KS, METRICS, RESULTS, read_rows, write_rows


def walk(x, alpha):
    source = np.maximum(1, x.getnnz(axis=0)).astype(np.float32) ** -alpha
    activity = np.maximum(1, x.getnnz(axis=1)).astype(np.float32) ** -alpha
    base = (x.T @ x.multiply(activity[:, None])).tocsr()
    base.setdiag(0)
    base.eliminate_zeros()
    return base.multiply(source[:, None]).tocsr()


def restricted(base, freq, beta, limit):
    g = base.copy()
    g.data *= np.maximum(1, freq).astype(np.float32)[g.indices] ** -beta
    if limit:
        for start, end in zip(g.indptr[:-1], g.indptr[1:]):
            if end - start <= limit:
                continue
            values = g.data[start:end]
            threshold = np.partition(values, len(values) - limit)[-limit]
            keep = values > threshold
            tied = np.flatnonzero(values == threshold)
            order = np.argsort(g.indices[start:end][tied], kind="stable")
            keep[tied[order[: limit - int(keep.sum())]]] = True
            values[~keep] = 0
        g.eliminate_zeros()
    return g


def metrics(fold, graph, freq, ks):
    kernel = library()
    ks = np.asarray(ks, np.int32)
    zero = np.zeros((1, 2), np.float32)
    outputs = []
    for start in range(0, fold.h.shape[0], 64):
        end = min(start + 64, fold.h.shape[0])
        if graph is None:
            p = np.broadcast_to(freq, (end - start, len(freq))).astype(np.float32, order="C")
        else:
            p = (fold.h[start:end] @ graph).toarray(order="C")
        outputs.append(rank_block(kernel, p, p, p, fold.labels(start, end), zero, ks)[:, 0])
    return np.concatenate(outputs)


def run(name, tag, stage):
    folder = ART / name
    x = sparse.load_npz(folder / f"fit-{tag}.npz").tocsr()
    freq = x.getnnz(axis=0)
    key = f"{name}-{tag}"
    path = RESULTS / "graph-validation" / f"{key}.csv"
    if stage == "val":
        if path.exists():
            return
        fold = load_fold(folder, "val", sample_size=1024)
        rows = []
        for alpha in (0, 0.5, 1, 1.5):
            base = walk(x, alpha)
            for beta in (0, 0.25, 0.5, 0.75, 1):
                for limit in (0, 100, 500):
                    g = restricted(base, freq, beta, limit)
                    v = metrics(fold, g, freq, [100])[:, 0, 0].mean()
                    rows.append({"alpha": alpha, "beta": beta, "limit": limit, "ndcg100": f"{v:.9f}"})
        write_rows(path, rows)
    else:
        fold = load_fold(folder, "test")
        selected = max(read_rows(path), key=lambda r: float(r["ndcg100"]))
        base = walk(x, float(selected["alpha"]))
        graph = restricted(base, freq, float(selected["beta"]), int(selected["limit"]))
        del base
        rows, events = [], {}
        for model, g in [("walk", graph), ("popular", None)]:
            event = metrics(fold, g, freq, KS)
            events[model] = event.astype(np.float32)
            for k, means in zip(KS, event.mean(axis=0)):
                rows.append(
                    dict(
                        model=model,
                        k=k,
                        n=len(event),
                        **{key: f"{v:.9f}" for key, v in zip(METRICS, means)},
                    )
                )
        write_rows(RESULTS / "graph-test" / f"{key}.csv", rows)
        np.savez_compressed(folder / f"events-graph-{tag}.npz", **events)
    print(f"{stage} graph {key}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    p.add_argument("fit", default="full", nargs="?")
    a = p.parse_args()
    run(a.dataset, a.fit, a.stage)
