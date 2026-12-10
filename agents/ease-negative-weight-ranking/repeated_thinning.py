"""Repeat the equal-interaction training intervention on fixed MovieLens-1M users."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from data import ART
from fit import fit
from scipy import sparse
from scoring import Fold, components, load_fold, measure
from study import RESULTS, write_rows


def draw_graphs(x, seed):
    rng = np.random.default_rng(seed)
    cap = x.copy()
    for start, end in zip(cap.indptr[:-1], cap.indptr[1:]):
        if end - start > 8:
            keep = rng.choice(end - start, 8, False)
            cap.data[start:end] = 0
            cap.data[start + keep] = 1
    cap.eliminate_zeros()
    order = rng.permutation(x.shape[0])
    count = np.cumsum(np.diff(x.indptr)[order])
    stop = int(np.searchsorted(count, cap.nnz))
    complete = x[order[: stop + 1]].copy()
    start, end = complete.indptr[-2:]
    complete.data[start + rng.choice(end - start, int(count[stop]) - cap.nnz, False)] = 0
    complete.eliminate_zeros()
    assert cap.nnz == complete.nnz
    return cap, complete


def common_fold(f, mask):
    unseen = np.flatnonzero(~mask)
    excluded = sparse.csr_matrix(
        (np.ones(len(unseen), np.float32), (np.zeros(len(unseen), int), unseen)), shape=(1, len(mask))
    )
    excluded = sparse.vstack([excluded] * len(f.sample), format="csr")
    h = f.h.multiply(mask).tocsr()
    y = f.y.multiply(mask).tocsr()
    h.eliminate_zeros()
    y.eliminate_zeros()
    # Keep the paired user population; record users with no common warm target.
    return Fold(h, y, f.dislikes, excluded, f.sample)


def crossed_interval(values, seed=11379):
    values = np.asarray(values)
    rng = np.random.default_rng(seed)
    means = []
    for _ in range(4000):
        which = rng.integers(len(values), size=len(values))
        users = rng.integers(values.shape[1], size=values.shape[1])
        means.append(values[which].mean(0)[users].mean())
    return values.mean(), *np.quantile(means, [0.025, 0.975])


def run():
    folder = ART / "ml-1m"
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    f = load_fold(folder, "test")
    records, draws = [], {"all": [], "common": []}
    within = {}
    for seed in range(36121, 36137):
        caps, complete = draw_graphs(x, seed)
        mask = (caps.getnnz(axis=0) > 0) & (complete.getnnz(axis=0) > 0)
        common = common_fold(f, mask)
        scores = {}
        with TemporaryDirectory(dir=ART, prefix="repeat-") as tmp:
            work = Path(tmp)
            for name, g in [("cap8", caps), ("matched", complete)]:
                sparse.save_npz(work / f"fit-{name}.npz", g)
                fit(work, name, 80)
                direct = (g.T @ g).nnz - np.count_nonzero(g.getnnz(axis=0))
                for scope, fold in [("all", f), ("common", common)]:
                    with components(work, name, 80, "full", fold) as comp:
                        event = measure(comp, fold, [(-1, -1), (-1, 0), (-1, 1)], [100])[:, :, 0, 0]
                    diff = event[:, 2] - event[:, 0]
                    scores[name, scope] = diff
                    for contrast, values in [
                        ("flip", diff),
                        ("plus_minus_zero", event[:, 2] - event[:, 1]),
                        ("minus_minus_zero", event[:, 0] - event[:, 1]),
                    ]:
                        within.setdefault((name, scope, contrast), []).append(values)
                    records.append(
                        {
                            "seed": seed,
                            "graph": name,
                            "catalog": scope,
                            "events": g.nnz,
                            "fit_users": g.shape[0],
                            "common_items": int(mask.sum()),
                            "direct_pairs": direct,
                            "users": len(diff),
                            "zero_targets": int(np.sum(fold.y.getnnz(axis=1) == 0)),
                            "minus": event[:, 0].mean(),
                            "zero": event[:, 1].mean(),
                            "plus": event[:, 2].mean(),
                            "flip": diff.mean(),
                        }
                    )
        for scope, replicates in draws.items():
            replicates.append(scores["cap8", scope] - scores["matched", scope])
    summary = []
    for scope, data in draws.items():
        values = np.asarray(data)
        _, lo, hi = crossed_interval(values)
        summary.append(
            {
                "catalog": scope,
                "draws": len(values),
                "effect": values.mean(),
                "lo": lo,
                "hi": hi,
                "min_draw": values.mean(1).min(),
                "max_draw": values.mean(1).max(),
            }
        )
    np.savez_compressed(folder / "events-repeat.npz", **{k: np.asarray(v) for k, v in draws.items()})
    write_rows(RESULTS / "repeat-draws.csv", records)
    write_rows(RESULTS / "repeat-summary.csv", summary)
    outcome = []
    for (graph, catalog, contrast), values in within.items():
        effect, lo, hi = crossed_interval(values)
        outcome.append(
            {
                "graph": graph,
                "catalog": catalog,
                "contrast": contrast,
                "effect": effect,
                "lo": lo,
                "hi": hi,
            }
        )
    write_rows(RESULTS / "repeat-within.csv", outcome)


if __name__ == "__main__":
    run()
