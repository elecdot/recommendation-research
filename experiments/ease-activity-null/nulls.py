"""Fit Yelp fixed-margin nulls and retain their degree-conditioned negative magnitudes."""

import sys
from pathlib import Path

import numpy as np
from curveball import check_toy, checkpoints
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "agents/ease-negative-weight-ranking"))
from data import ART
from fit import inverse, target_blocks
from study import write_rows

DATA = ART / "yelp"
OUT = HERE / "results"
CACHE = ROOT / "artifacts/ease-activity-null"
SEEDS = {121001: 16, 121002: 16, 121003: 32, 121004: 32}
RIDGE = 256


def graph_diagnostic(x, h):
    g = (x.T @ x).tocsr()
    g.setdiag(0)
    g.eliminate_zeros()
    count, mass = g.nnz, int(g.sum(dtype=np.float64))
    g.data.fill(1)
    reach = (h @ g).tocsr()
    reach.data.fill(1)
    reach = (reach - reach.multiply(h)).tocsr()
    reach.eliminate_zeros()
    return count, mass, reach


def prune(values, keys, k):
    v, groups = np.concatenate(values), np.concatenate(keys)
    if len(v) < k:
        return v, groups, 0.0
    magnitudes = np.abs(v)
    magnitudes.partition(len(v) - k)
    threshold = float(magnitudes[-k])
    keep = np.abs(v) >= threshold
    return v[keep], groups[keep], threshold


def retained_weights(blocks, catalog, make_keys, keep_count=None):
    # The global cutoff can only rise as target blocks are added. This keeps
    # boundary ties and drops the dense working bank as each block is consumed.
    k = keep_count or catalog**2 - int(np.ceil(0.99 * (catalog**2 - 1)))
    values, keys = [], []
    bound = 0.0
    saved = 0
    for start, block in blocks:
        flat = block.ravel()
        take = np.flatnonzero(abs(flat) >= bound) if bound > 0 else np.flatnonzero(flat)
        values.append(flat[take])
        keys.append(make_keys(start, take))
        saved += len(take)
        if saved > 2 * k:
            v, g, bound = prune(values, keys, k)
            values, keys, saved = [v], [g], len(v)
    return prune(values, keys, k)


def aggregate_blocks(blocks, codes, catalog, keep_count=None):
    n = len(codes)
    sizes = np.bincount(codes)
    nclass = len(sizes)
    groupsize = sizes[:, None] * sizes[None, :] - np.diag(sizes)

    def group(start, take):
        return (codes[take % n] * nclass + codes[start + take // n]).astype(np.int32)

    v, g, bound = retained_weights(blocks, catalog, group, keep_count)
    negative = v < 0
    mass = np.bincount(g[negative], weights=-v[negative], minlength=nclass**2).reshape(
        nclass, nclass
    )
    means = np.divide(mass, groupsize, out=np.zeros_like(mass), where=groupsize > 0)
    np.testing.assert_allclose(
        (groupsize * means).sum(), -v[negative].sum(dtype=np.float64), rtol=1e-10
    )
    return means, {
        "cutoff": bound,
        "retained": len(v),
        "negative": int(negative.sum()),
        "negative_mass": float(mass.sum()),
    }


def fitted_blocks(x, ridge):
    dual = x.shape[0] < x.shape[1]
    gram = (x @ x.T if dual else x.T @ x).toarray(order="F")
    precision = inverse(gram, ridge)
    del gram
    yield from target_blocks(x, precision, dual)


def fit_null(y, ridge=RIDGE):
    pop = y.getnnz(axis=0)
    x = y[:, pop > 0].tocsr()
    degrees, classes = np.unique(pop[pop > 0], return_inverse=True)
    means, metadata = aggregate_blocks(
        fitted_blocks(x, ridge), classes.astype(np.int32), len(pop)
    )
    return degrees, means, metadata


def fit_bank(y, ridge=RIDGE):
    """Return the pruned empirical fit in history-by-candidate orientation."""
    warm = np.flatnonzero(y.getnnz(axis=0))
    n = len(warm)
    dtype = np.int32 if n * n <= np.iinfo(np.int32).max else np.int64

    def position(start, take):
        return (start * n + take).astype(dtype)

    values, pos, bound = retained_weights(
        fitted_blocks(y[:, warm].tocsr(), ridge), y.shape[1], position
    )
    bank = sparse.csr_matrix(
        (values, (warm[pos % n], warm[pos // n])), shape=(y.shape[1], y.shape[1])
    )
    return bank, {
        "cutoff": bound,
        "retained": int(bank.nnz),
        "negative": int(np.count_nonzero(values < 0)),
    }


def check_pruning():
    rng = np.random.default_rng(99)
    n = 19
    # Deliberate ties and an uneven partition exercise the streaming order statistic.
    b = rng.integers(-5, 6, (n, n)).astype(np.float32)
    np.fill_diagonal(b, 0)
    codes = np.arange(n, dtype=np.int32) % 4
    w, record = aggregate_blocks(
        ((s, b[s : s + 2]) for s in range(0, n, 2)), codes, n + 3, keep_count=60
    )
    threshold = np.sort(abs(b).ravel())[-60]
    assert threshold == record["cutoff"] and record["retained"] == np.count_nonzero(
        abs(b) >= threshold
    )
    for i in range(4):
        for j in range(4):
            targets, sources = np.where(
                (codes[:, None] == j) & (codes[None, :] == i) & ~np.eye(n, dtype=bool)
            )
            v = b[targets, sources]
            np.testing.assert_allclose(
                w[i, j], np.where(v <= -threshold, -v, 0).mean(dtype=float)
            )


def check_dense_reference():
    rng = np.random.default_rng(169)
    x = sparse.csr_matrix(rng.random((63, 95)) < 0.48, dtype=np.float32)
    x = sparse.hstack([x, sparse.csr_matrix((63, 3), dtype=np.float32)]).tocsr()
    degree, pooled, record = fit_null(x, ridge=1)
    precision = np.linalg.inv((x.T @ x).toarray().astype(float) + np.eye(x.shape[1]))
    weights = (-precision / precision.diagonal()).astype(np.float32)
    np.fill_diagonal(weights, 0)
    weights[abs(weights) < np.quantile(abs(weights), 0.99)] = 0
    bank, empirical = fit_bank(x, ridge=1)
    np.testing.assert_allclose(bank.toarray(), weights, atol=1e-7)
    assert (
        empirical["retained"] == record["retained"]
        and empirical["cutoff"] == record["cutoff"]
    )
    neg = np.maximum(-weights, 0)
    freq = x.getnnz(axis=0)
    distinct = ~np.eye(len(freq), dtype=bool)
    assert record["negative"] == np.count_nonzero(neg) > 0
    for i, di in enumerate(degree):
        for j, dj in enumerate(degree):
            pairs = distinct & (freq[:, None] == di) & (freq[None, :] == dj)
            expected = neg[pairs].mean(dtype=float) if pairs.any() else 0
            np.testing.assert_allclose(pooled[i, j], expected, atol=1e-7)


def main():
    check_toy()
    check_pruning()
    check_dense_reference()
    OUT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    x = sparse.load_npz(DATA / "fit-full.npz").tocsr()
    validate = sparse.load_npz(DATA / "val-history.npz").tocsr()
    users = np.sort(np.random.default_rng(78291).choice(validate.shape[0], 128, False))
    h = validate[users]
    edges, mass, observed = graph_diagnostic(x, h)
    profiles = x.getnnz(axis=1).astype(np.int64)
    assert mass == sum(profiles * (profiles - 1))
    size0 = observed.getnnz(axis=1)
    diagnostics = [
        {
            "seed": "observed",
            "attempts": 0,
            "unchanged": 0,
            "retained_edge_fraction": 1,
            "directed_pairs": edges,
            "total_pair_mass": mass,
            "median_pool": np.median(size0),
            "median_jaccard": 1,
        }
    ]
    fits = []
    for seed, last in SEEDS.items():
        for attempts, unchanged, y in checkpoints(x, seed, sorted({8, 16, last})):
            edges, mass1, reach = graph_diagnostic(y, h)
            assert mass1 == mass
            size = reach.getnnz(axis=1)
            common = reach.multiply(observed).getnnz(axis=1)
            diagnostics.append(
                {
                    "seed": seed,
                    "attempts": attempts,
                    "unchanged": unchanged,
                    "retained_edge_fraction": x.multiply(y).nnz / x.nnz,
                    "directed_pairs": edges,
                    "total_pair_mass": mass1,
                    "median_pool": np.median(size),
                    "median_jaccard": np.median(common / (size0 + size - common)),
                }
            )
        print(
            f"Refitting ridge {RIDGE} after {attempts} attempted trades, seed {seed}.",
            flush=True,
        )
        degree, mean, rec = fit_null(y)
        np.savez_compressed(CACHE / f"null-{seed}.npz", degree=degree, mean=mean)
        fits.append(dict(seed=seed, trades_per_row=last, **rec))
        write_rows(OUT / "rewiring.csv", diagnostics)
        write_rows(OUT / "null-fits.csv", fits)
        print(f"Seed {seed}: {rec['negative']} retained negative weights.", flush=True)


if __name__ == "__main__":
    main()
