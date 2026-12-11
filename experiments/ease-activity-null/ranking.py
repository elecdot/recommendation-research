"""Evaluate the observed negative residual on top of a degree-null EASE reference."""

import csv
import json
from hashlib import file_digest, sha256
from itertools import product

import numpy as np
from nulls import CACHE, DATA, OUT, RIDGE, ROOT, SEEDS
from scipy import sparse
from scipy.stats import t
from scoring import Fold, library, load_fold, membership, rank_block
from study import write_rows


def subset(fold, users):
    return Fold(*(g[users] for g in (fold.h, fold.y, fold.dislikes, fold.known_dislikes)), users)


class Scorer:
    def __init__(self, train=None, weights=None):
        if train is None and weights is None:
            train = sparse.load_npz(DATA / "fit-full.npz").tocsr()
            bank_path = DATA / "selected-ridge-256-p01.npz"
            with bank_path.open("rb") as stream:
                assert (
                    file_digest(stream, "sha256").hexdigest()
                    == "39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b"
                )
            weights = sparse.load_npz(bank_path).tocsr()
        if train is None or weights is None or weights.shape != (train.shape[1], train.shape[1]):
            raise ValueError("The training graph and empirical item bank must have the same catalog.")
        self.freq = train.getnnz(axis=0)
        self.warm = np.flatnonzero(self.freq)
        pop = self.freq[self.warm]
        self.degree, self.codes = np.unique(pop, return_inverse=True)
        self.degree_hist = membership(self.codes, np.ones(len(pop), np.float32))
        octave = np.floor(np.log2(pop)).astype(int)
        self.octave_hist = membership(octave, np.ones(len(pop), np.float32))
        self.positive = weights.maximum(0)
        self.negative = (-weights).maximum(0)
        self.positive.eliminate_zeros()
        self.negative.eliminate_zeros()
        pool = membership(octave, pop.astype(float))
        numer = (pool @ self.negative[self.warm]).toarray()
        denom = np.broadcast_to(np.asarray(pool.sum(axis=1)), numer.shape).copy()
        denom[octave, self.warm] -= pop
        self.mean = np.divide(numer, denom, out=np.zeros_like(numer), where=denom > 0).astype(
            np.float32
        )
        self.kernel = library()

    def scale(self, table):
        # Match the across-target spread of the average negative magnitude in
        # training-frequency units. A free coefficient still controls its use.
        pop = self.freq[self.warm]
        mass = np.bincount(self.codes, weights=pop)
        null_mean = ((mass @ table)[self.codes] - pop * table[self.codes, self.codes]) / (
            pop.sum() - pop
        )
        actual = np.asarray(self.negative.T @ self.freq, dtype=float)[self.warm] / (pop.sum() - pop)

        def deviation(v):
            return np.sqrt(np.average((v - np.average(v, weights=pop)) ** 2, weights=pop))

        spread = deviation(null_mean)
        return deviation(actual) / spread if spread > 0 else 1.0

    def evaluate(self, fold, table, scale, rules, cutoffs, *, degree_centered=False):
        """Use (a,c,b) on (e,ref,m-e), or (alpha,gamma,beta) on (e,ref,m-ref)."""
        ks = np.asarray(cutoffs, np.int32)
        out = np.empty((len(fold.sample), len(rules), len(ks)))
        for start in range(0, len(out), 32):
            end = min(start + 32, len(out))
            h = fold.h[start:end]
            hw = h[:, self.warm]
            p = (h @ self.positive).toarray(order="C")
            m = (h @ self.negative).toarray(order="C")
            e = (hw @ self.octave_hist.T).toarray() @ self.mean
            profile = (hw @ self.degree_hist.T).toarray()
            null = np.zeros_like(p)
            by_degree = profile @ np.asarray(scale * table, dtype=np.float32)
            null[:, self.warm] = by_degree[:, self.codes]
            residual = np.ascontiguousarray(m - (null if degree_centered else e))
            labels = fold.labels(start, end)
            for a in sorted({r[0] for r in rules}):
                ids = [i for i, r in enumerate(rules) if r[0] == a]
                coeff = np.asarray([rules[i][1:] for i in ids], np.float32)
                base = np.ascontiguousarray(p + np.float32(a) * e)
                values = rank_block(self.kernel, base, null, residual, labels, coeff, ks)
                out[start:end, ids] = values[:, :, :, 0]
        return out


FAMILIES = {
    "degree_null": lambda r: r[2] == 0,
    "plus_observed_residual": lambda r: True,
    "nonzero_challenger": lambda r: r[2] != 0,
    "original_background": lambda r: r[1] == r[2] == 0,
    "observed_only": lambda r: r[1] == 0,
}


def best(scored, name):
    choices = [r for r in scored if FAMILIES[name](r)]
    return max(choices, key=lambda r: (scored[r], -abs(r[2]), -abs(r[1]), -abs(r[0])))


def select_rules(scorer, screen, pooled, scale):
    grid = [-4, -2, -1, 0, 1, 2, 4]
    rules = list(product(grid, grid, sorted([*grid, 1.75])))
    values = scorer.evaluate(screen, pooled, scale, rules, [100])[:, :, 0].mean(0)
    scored = dict(zip(rules, values))
    extra = set()
    for family, admissible in FAMILIES.items():
        a, c, b = best(scored, family)

        def near(v):
            step = 0.25 * max(1, abs(v))
            return (v - step, v, v + step)

        for r in product(near(a), near(c), near(b)):
            if admissible(r):
                extra.add(r)
    extra = sorted(extra - set(scored))
    more = scorer.evaluate(screen, pooled, scale, extra, [100])[:, :, 0].mean(0)
    scored.update(zip(extra, more))
    return scored


def validation_cohorts():
    full = load_fold(DATA, "val")
    screen = load_fold(DATA, "val", 1024)
    rest = np.setdiff1d(full.sample, screen.sample)
    old_extra = np.random.default_rng(48791).choice(rest, 2048, False)
    check = subset(full, np.setdiff1d(rest, old_extra))
    assert len(check.sample) == 1418 and not np.intersect1d(screen.sample, check.sample).size
    return screen, check


def main():
    scorer = Scorer()
    tables = {}
    for seed in SEEDS:
        with np.load(CACHE / f"null-{seed}.npz") as f:
            np.testing.assert_array_equal(f["degree"], scorer.degree)
            tables[seed] = f["mean"]
    pooled = np.mean(list(tables.values()), axis=0)
    scale = scorer.scale(pooled)
    screen, check = validation_cohorts()
    scored = select_rules(scorer, screen, pooled, scale)
    original = (
        ROOT / "agents/ease-negative-weight-ranking/results/validation/yelp-full-p01-256-refined.csv"
    )
    with original.open() as f:
        reference = next(
            float(r["ndcg100"])
            for r in csv.DictReader(f)
            if r["reference"] == "item"
            and r["signal"] == "actual"
            and float(r["a"]) == -2
            and float(r["b"]) == 1.75
        )
    np.testing.assert_allclose(scored[-2, 0, 1.75], reference, atol=2e-6, rtol=0)
    write_rows(
        OUT / "selection.csv",
        [{"a": a, "c": c, "b": b, "screen_ndcg100": v} for (a, c, b), v in sorted(scored.items())],
    )
    choices = {name: best(scored, name) for name in FAMILIES}
    write_rows(
        OUT / "choices.csv",
        [
            {"family": name, "a": r[0], "c": r[1], "b": r[2], "screen_ndcg100": scored[r]}
            for name, r in choices.items()
        ],
    )
    cutoffs = [20, 100, 500]
    distinct = list(dict.fromkeys(choices.values()))
    values = scorer.evaluate(check, pooled, scale, distinct, cutoffs)
    outcome = {name: values[:, distinct.index(r)] for name, r in choices.items()}
    rows = []
    for name, result in outcome.items():
        for j, k in enumerate(cutoffs):
            delta = result[:, j] - outcome["degree_null"][:, j]
            width = t.ppf(0.975, len(delta) - 1) * delta.std(ddof=1) / np.sqrt(len(delta))
            rows.append(
                {
                    "family": name,
                    "k": k,
                    "users": len(delta),
                    "ndcg": result[:, j].mean(),
                    "minus_degree_null": delta.mean(),
                    "lo": delta.mean() - width,
                    "hi": delta.mean() + width,
                }
            )
    write_rows(OUT / "holdback.csv", rows)
    two = [choices["degree_null"], choices["plus_observed_residual"]]
    sensitivity = []
    for seed, table in tables.items():
        v = scorer.evaluate(check, table, scale, two, [100])[:, :, 0]
        sensitivity.append(
            {
                "seed": seed,
                "degree_null": v[:, 0].mean(),
                "plus_observed": v[:, 1].mean(),
                "difference": np.mean(v[:, 1] - v[:, 0]),
            }
        )
    write_rows(OUT / "chain-sensitivity.csv", sensitivity)
    meta = {
        "source": "Yelp2018 as split by the AbsEASE authors",
        "ridge": RIDGE,
        "prune_fraction": 0.01,
        "calibration_users": len(screen.sample),
        "assessment_users": len(check.sample),
        "degree_scale": scale,
        "original_rule_screen_ndcg100": scored[-2, 0, 1.75],
        "screen_id_sha256": sha256(screen.sample.astype("<i8").tobytes()).hexdigest(),
        "assessment_id_sha256": sha256(check.sample.astype("<i8").tobytes()).hexdigest(),
    }
    (OUT / "run.json").write_text(json.dumps(meta, indent=2) + "\n")
    print([r for r in rows if r["k"] == 100], flush=True)


if __name__ == "__main__":
    main()
