"""Replay the two selected scorers and switch the residual with shared coefficients fixed."""

import csv
import json

import numpy as np
from nulls import CACHE, DATA, OUT, SEEDS
from ranking import Scorer, load_fold
from scipy.stats import t
from study import write_rows


def main():
    sc = Scorer()
    with (OUT / "choices.csv").open() as f:
        choices = {r["family"]: tuple(float(r[k]) for k in ("a", "c", "b")) for r in csv.DictReader(f)}
    degree = choices["degree_null"]
    real = choices["plus_observed_residual"]
    rules = [degree, real, (*degree[:2], real[2]), (*real[:2], 0.0)]
    with (OUT / "run.json").open() as stream:
        scale = json.load(stream)["degree_scale"]
    tables = []
    for seed in SEEDS:
        with np.load(CACHE / f"null-{seed}.npz") as f:
            tables.append(f["mean"])
    null = np.asarray(scale * np.mean(tables, axis=0), np.float32)
    full = load_fold(DATA, "val")
    first = np.sort(np.random.default_rng(78291).choice(full.h.shape[0], 1024, False))
    rest = np.setdiff1d(np.arange(full.h.shape[0]), first)
    users = np.setdiff1d(rest, np.random.default_rng(48791).choice(rest, 2048, False))
    ks = (20, 100, 500)
    discount = 1 / np.log2(np.arange(500) + 2)
    ideal = np.r_[0, np.cumsum(discount)]
    events = np.empty((len(users), len(rules), len(ks)))
    for j, u in enumerate(users):
        hist = full.h.indices[full.h.indptr[u] : full.h.indptr[u + 1]]
        true = full.y.indices[full.y.indptr[u] : full.y.indptr[u + 1]]
        pop = sc.freq[hist]
        pop = pop[pop > 0]
        p = np.asarray(sc.positive[hist].sum(axis=0)).ravel()
        m = np.asarray(sc.negative[hist].sum(axis=0)).ravel()
        e = sc.mean[np.floor(np.log2(pop)).astype(int)].sum(axis=0)
        m0 = np.zeros_like(p)
        m0[sc.warm] = null[np.searchsorted(sc.degree, pop)].sum(axis=0)[sc.codes]
        for i, (a, c, b) in enumerate(rules):
            scores = p + a * e + c * m0 + b * (m - e)
            scores[hist] = -np.inf
            top = np.argsort(-scores, kind="stable")[:500]
            dcg = np.cumsum(np.isin(top, true) * discount)
            events[j, i] = [dcg[k - 1] / ideal[min(k, len(true))] for k in ks]
    with (OUT / "holdback.csv").open() as f:
        recorded = {(r["family"], int(r["k"])): float(r["ndcg"]) for r in csv.DictReader(f)}
    for i, name in enumerate(("degree_null", "plus_observed_residual")):
        np.testing.assert_allclose(
            events[:, i].mean(0), [recorded[name, k] for k in ks], atol=2e-6, rtol=0
        )
    rows = []
    for label, left, right in [("hold_null_calibration", 2, 0), ("hold_full_calibration", 1, 3)]:
        for j, k in enumerate(ks):
            delta = events[:, left, j] - events[:, right, j]
            width = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
            rows.append(
                {
                    "comparison": label,
                    "k": k,
                    "a": rules[left][0],
                    "c": rules[left][1],
                    "added_b": rules[left][2],
                    "diff": delta.mean(),
                    "lo": delta.mean() - width,
                    "hi": delta.mean() + width,
                }
            )
    write_rows(OUT / "fixed-calibration.csv", rows)
    np.savez_compressed(
        CACHE / "check-users.npz", validation_positions=users, ndcg=events, cutoffs=ks, rules=rules
    )
    print("Reproduced all six selected-rule means by full sorting on the 1,418 development users.")


if __name__ == "__main__":
    main()
