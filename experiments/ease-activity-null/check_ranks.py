"""Replay the frozen Yelp rules and switch each residual at fixed background coefficients."""

import csv
import json
from hashlib import sha256

import numpy as np
from nulls import CACHE, DATA, OUT, SEEDS
from ranking import Scorer, load_fold, subset
from scipy.stats import t
from study import write_rows


def paired_difference(with_residual, without_residual):
    delta = with_residual - without_residual
    mean = delta.mean()
    width = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
    return {"diff": mean, "lo": mean - width, "hi": mean + width}


def replay_centered(sc, fold, table, fit_scale, selected, original_ndcg, ks):
    rows = []
    for basis, ref_scale in (("fitted_scale", fit_scale), ("native_magnitude", 1.0)):
        # The historical c multiplies fit_scale * table. Here gamma multiplies ref_scale * table.
        null, full = [(a - b, c * fit_scale / ref_scale + b, b) for a, c, b in selected]
        rules = [null, full, (*null[:2], full[2]), (*full[:2], null[2])]
        values = sc.evaluate(fold, table, ref_scale, rules, ks, degree_centered=True)

        # Cross-check all four scorers in the original ranking.py coordinates.
        equivalent = [
            (alpha + beta, (gamma - beta) * ref_scale / fit_scale, beta)
            for alpha, gamma, beta in rules
        ]
        legacy = sc.evaluate(fold, table, fit_scale, equivalent, ks)
        # At 500, float32 summation order can exchange nearly tied items.
        for direct, replay in ((values[:, :2], original_ndcg), (values, legacy)):
            np.testing.assert_allclose(direct, replay, atol=1e-5, rtol=0)
        for anchor, off, on in (("degree_null", 0, 2), ("full", 3, 1)):
            for j, k in enumerate(ks):
                without = values[:, off, j]
                with_residual = values[:, on, j]
                rows.append(
                    {
                        "reference": basis,
                        "reference_scale": ref_scale,
                        "background_anchor": anchor,
                        "alpha": rules[on][0],
                        "gamma": rules[on][1],
                        "beta_off": rules[off][2],
                        "beta_on": rules[on][2],
                        "k": k,
                        "users": len(without),
                        "ndcg_off": without.mean(),
                        "ndcg_on": with_residual.mean(),
                        **paired_difference(with_residual, without),
                    }
                )
    write_rows(OUT / "degree-centered-fixed.csv", rows)


def main():
    sc = Scorer()
    with (OUT / "choices.csv").open() as f:
        choices = {r["family"]: tuple(float(r[k]) for k in ("a", "c", "b")) for r in csv.DictReader(f)}
    degree = choices["degree_null"]
    real = choices["plus_observed_residual"]
    rules = [degree, real, (*degree[:2], real[2]), (*real[:2], 0.0)]
    with (OUT / "run.json").open() as stream:
        run = json.load(stream)
    scale = run["degree_scale"]
    tables = []
    for seed in SEEDS:
        with np.load(CACHE / f"null-{seed}.npz") as f:
            np.testing.assert_array_equal(f["degree"], sc.degree)
            tables.append(f["mean"])
    table = np.mean(tables, axis=0)
    np.testing.assert_allclose(sc.scale(table), scale, rtol=1e-12, atol=0)
    null = np.asarray(scale * table, np.float32)
    full = load_fold(DATA, "val")
    first = np.sort(np.random.default_rng(78291).choice(full.h.shape[0], 1024, False))
    rest = np.setdiff1d(np.arange(full.h.shape[0]), first)
    users = np.setdiff1d(rest, np.random.default_rng(48791).choice(rest, 2048, False))
    assert sha256(users.astype("<i8").tobytes()).hexdigest() == run["assessment_id_sha256"]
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
            rows.append(
                {
                    "comparison": label,
                    "k": k,
                    "a": rules[left][0],
                    "c": rules[left][1],
                    "added_b": rules[left][2],
                    **paired_difference(events[:, left, j], events[:, right, j]),
                }
            )
    write_rows(OUT / "fixed-calibration.csv", rows)
    np.savez_compressed(
        CACHE / "check-users.npz", validation_positions=users, ndcg=events, cutoffs=ks, rules=rules
    )
    replay_centered(sc, subset(full, users), table, scale, (degree, real), events[:, :2], ks)
    print(f"Checked both selected rules and both centered ablations on {len(users)} development users.")


if __name__ == "__main__":
    main()
