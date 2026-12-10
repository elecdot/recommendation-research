"""Does ordinary unsigned propagation of one additional item step suffice?"""

import argparse
from itertools import product

import numpy as np
from data import ART
from graph import restricted, walk
from scipy import sparse
from scoring import library, load_fold, rank_block
from study import KS, METRICS, RESULTS, read_rows, write_rows


def transition(base, freq, penalty, limit):
    graph = restricted(base, freq, penalty, limit)
    mass = np.asarray(graph.sum(axis=1)).ravel()
    scale = np.divide(1, mass, where=mass > 0, out=np.zeros_like(mass))
    return graph.multiply(scale[:, None]).tocsr()


def evaluate(fold, graph, freq, pairs, ks):
    kernel = library()
    ks = np.asarray(ks, np.int32)
    out = np.empty((len(fold.sample), len(pairs), len(ks), 4))
    for start in range(0, len(out), 32):
        end = min(start + 32, len(out))
        first = fold.h[start:end] @ graph
        second = (first @ graph).toarray()
        first = first.toarray()
        labels = fold.labels(start, end)
        for beta in sorted({p[1] for p in pairs}):
            factors = np.maximum(1, freq).astype(np.float32) ** (-beta)
            one = np.ascontiguousarray(first * factors)
            delta = np.ascontiguousarray((second - first) * factors)
            which = [i for i, p in enumerate(pairs) if p[1] == beta]
            c = np.asarray([[pairs[i][0], 0] for i in which], np.float32)
            out[start:end, which] = rank_block(kernel, one, delta, one, labels, c, ks)
    return out


def run(name, stage):
    folder = ART / name
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    freq = x.getnnz(axis=0)
    path = RESULTS / "walk-mixture-validation" / f"{name}.csv"
    if stage == "val":
        if path.exists() and any(float(r["mix"]) < 0 for r in read_rows(path)):
            return
        rows = []
        fold = load_fold(folder, "val", 1024)
        for alpha in (0.5, 1):
            base = walk(x, alpha)
            for penalty, limit in product((0, 0.5), (50, 200, 0)):
                g = transition(base, freq, penalty, limit)
                mixes = (-4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1)
                pairs = list(product(mixes, (0, 0.25, 0.5, 0.75, 1)))
                values = evaluate(fold, g, freq, pairs, [100])[:, :, 0, 0].mean(0)
                for (mix, beta), v in zip(pairs, values):
                    rows.append(
                        {
                            "alpha": alpha,
                            "penalty": penalty,
                            "limit": limit,
                            "mix": mix,
                            "beta": beta,
                            "ndcg100": f"{v:.9f}",
                        }
                    )
        write_rows(path, rows)
    else:
        best = max(read_rows(path), key=lambda r: float(r["ndcg100"]))
        base = walk(x, float(best["alpha"]))
        g = transition(base, freq, float(best["penalty"]), int(best["limit"]))
        fold = load_fold(folder, "test")
        event = evaluate(fold, g, freq, [(float(best["mix"]), float(best["beta"]))], KS)[:, 0]
        write_rows(
            RESULTS / "walk-mixture-test" / f"{name}.csv",
            [
                dict(k=k, **{m: f"{v:.9f}" for m, v in zip(METRICS, avg)})
                for k, avg in zip(KS, event.mean(axis=0))
            ],
        )
        np.save(folder / "events-walk-mixture.npy", event.astype(np.float32))
    print("walk mixture", stage, name, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    a = p.parse_args()
    run(a.dataset, a.stage)
