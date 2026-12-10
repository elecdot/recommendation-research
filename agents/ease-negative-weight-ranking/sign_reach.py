"""For the same sign flip, distinguish indirect input pairs from unreached targets."""

import numpy as np
from breakdown import top
from data import ART
from scipy import sparse
from scoring import components, load_fold
from study import RESULTS, SETTINGS, read_rows, write_rows
from summarize import contrast


def run(name, tag, density):
    folder = ART / name
    c = next(
        r
        for r in read_rows(RESULTS / "choices.csv")
        if (r["dataset"], r["fit"], r["density"], r["family"]) == (name, tag, density, "split")
    )
    a = float(c["a"])
    b = max(1, abs(float(c["b"])))
    f = load_fold(folder, "test")
    x = sparse.load_npz(folder / f"fit-{tag}.npz").tocsr()
    warm = x.getnnz(axis=0) > 0
    g = (x.T @ x).tocsr()
    g.setdiag(0)
    g.eliminate_zeros()
    g.data.fill(1)
    ks = [20, 100, 500]
    discount = 1 / np.log2(np.arange(500) + 2)
    ideal = np.r_[0, np.cumsum(discount)]
    # Columns are total NDCG and the contributions of direct, indirect and cold targets.
    values = np.empty((len(f.sample), 2, len(ks), 4))
    gated = np.zeros((len(f.sample), 4, len(ks)))
    pool_counts = np.empty(len(f.sample), int)
    actual = float(c["b"])
    with components(folder, tag, float(c["ridge"]), density, f, need_direct=True) as comp:
        for start in range(0, len(f.sample), 48):
            end = min(start + 48, len(f.sample))
            sl = slice(start, end)
            labels = f.labels(start, end)
            reach = (f.h[sl] @ g).toarray() > 0
            e = comp.counts[sl] @ comp.means
            p = comp.positive[sl] + np.float32(a) * e
            residual = comp.magnitude[sl] - e
            direct_residual = comp.direct[sl] - comp.counts[sl] @ comp.direct_means
            for sign, coef in enumerate((-b, b)):
                scores = p + np.float32(coef) * residual
                scores[labels == -2] = -np.inf
                for i, row in enumerate(scores):
                    ids = top(row, 500)
                    total = (labels[i] == 1).sum()
                    relevant = (labels[i, ids] == 1) * discount
                    categories = np.vstack(
                        [np.ones(500, bool), reach[i, ids], warm[ids] & ~reach[i, ids], ~warm[ids]]
                    )
                    sums = np.cumsum(categories * relevant, axis=1)
                    for j, k in enumerate(ks):
                        values[start + i, sign, j] = sums[:, k - 1] / ideal[min(total, k)]
            for i in range(end - start):
                candidates = np.flatnonzero(reach[i] & (labels[i] != -2))
                pool_counts[start + i] = len(candidates)
                if not len(candidates):
                    continue
                positive = p[i, candidates]
                rr = residual[i, candidates]
                total = int(np.count_nonzero(labels[i] == 1))
                for mode, score in enumerate(
                    (
                        positive - b * rr,
                        positive + b * rr,
                        positive + actual * rr,
                        positive + actual * direct_residual[i, candidates],
                    )
                ):
                    ids = candidates[top(score, min(500, len(candidates)))]
                    credit = np.cumsum((labels[i, ids] == 1) * discount[: len(ids)])
                    for j, k in enumerate(ks):
                        gated[start + i, mode, j] = credit[min(k, len(ids)) - 1] / ideal[min(total, k)]
    np.testing.assert_allclose(values[:, :, :, 0], values[:, :, :, 1:].sum(3), atol=1e-12)
    paths = np.load(folder / f"events-paths-{name}-{tag}-{density}.npz")
    for s, m in enumerate((-b, b)):
        other = paths[f"{m:g}_{m:g}"]
        np.testing.assert_allclose(
            values[:, s, :, 0].mean(0), other[:, [1, 3, 4], 0].mean(0, dtype=float), atol=2e-6
        )
    rows = []
    for j, k in enumerate(ks):
        for col, label in enumerate(("all", "direct_target", "indirect_target", "cold_target")):
            rows.append(
                dict(k=k, component=label, **contrast(values[:, 1, j, col], values[:, 0, j, col]))
            )
    write_rows(RESULTS / "sign-reach" / f"{name}-{density}.csv", rows)
    native = np.load(folder / f"events-{name}-{tag}-{density}.npz")["split"][:, [1, 3, 4], 0]
    records = []
    for j, k in enumerate(ks):
        for label, left, right in [
            ("gate_minus_full", gated[:, 2, j], native[:, j]),
            ("keep_minus_drop_indirect_residual", gated[:, 2, j], gated[:, 3, j]),
            ("gated_residual_sign_flip", gated[:, 1, j], gated[:, 0, j]),
        ]:
            records.append(
                dict(
                    k=k,
                    comparison=label,
                    median_candidates=int(np.median(pool_counts)),
                    not_enough=float(np.mean(pool_counts < k)),
                    **contrast(left, right),
                )
            )
    write_rows(RESULTS / "neighbor-candidates" / f"{name}-{density}.csv", records)
    print("sign reach", name, flush=True)


if __name__ == "__main__":
    for setting in SETTINGS[:3]:
        run(*setting)
