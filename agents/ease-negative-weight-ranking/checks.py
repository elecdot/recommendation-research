"""Small exact references for inversion, ranking, pruning and background interventions."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from city import cohort
from city import score as city_scores
from data import ART
from fit import fit, inverse, target_blocks
from gated_magnitudes import packed
from graph import restricted, walk
from nonnegative import solve
from paths import measure_paths
from popularity import scores as popularity_scores
from ridge_limit import construct
from scipy import optimize, sparse
from scoring import Components, Fold, components, cutoff, measure


def check_local_catalog():
    city = np.array([0, 0, 0, 1, 1, 1, -1])
    history = sparse.csr_matrix(
        [[1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 1, 0, 0], [0, 0, 1, 1, 0, 0, 0], [1, 0, 0, 0, 0, 0, 0]],
        dtype=np.float32,
    )
    targets = sparse.csr_matrix(
        [[0, 1, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1, 0], [0, 1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1, 0]],
        dtype=np.float32,
    )
    empty = sparse.csr_matrix(history.shape)
    f, modal, _ = cohort(Fold(history, targets, empty, empty, np.arange(4)), city)
    np.testing.assert_array_equal(f.sample, [0, 1])
    np.testing.assert_array_equal(modal, [0, 1])
    p = np.asarray([[8, 3, 2, 7, 5, 1, 10], [7, 1, 2, 10, 9, 5, 11]], np.float32)
    comp = Components(
        p, np.zeros_like(p), None, np.ones((2, 1), np.float32), np.zeros((1, 7), np.float32), None, 0
    )
    local = city_scores(comp, f, modal, city, [(0, 0)], True)
    mapped = city_scores(comp, f, modal, city, [(0, 0)], False)
    np.testing.assert_allclose(local[:, 0], [1, 1])
    np.testing.assert_allclose(mapped[:, 0], [1 / np.log2(4), 1 / np.log2(3)])


def check_missing_pattern(folder, fold, x, gram, weights, ridge):
    a, b = -0.75, 1.5
    cases = packed(folder, ridge, a, b, fold)
    freq = x.getnnz(axis=0)
    group = np.floor(np.log2(np.maximum(1, freq)))
    missing = gram == 0
    d = np.maximum(-weights, 0)
    for u, (fields, labels, total) in enumerate(cases):
        history = fold.h.indices[fold.h.indptr[u] : fold.h.indptr[u + 1]]
        candidates = np.flatnonzero(
            (gram[history] > 0).any(0) & ~np.isin(np.arange(len(freq)), history)
        )
        np.testing.assert_array_equal(labels, fold.y[u].toarray()[0, candidates])
        assert total == 1
        for k, j in enumerate(candidates):
            ei = opportunity = 0.0
            for i in history[freq[history] > 0]:
                source = (freq > 0) & (group == group[i]) & (np.arange(len(freq)) != j)
                absent = source & missing[:, j]
                if source.any():
                    ei += np.dot(freq[absent], d[absent, j]) / freq[source].sum()
                if missing[i, j] and absent.any():
                    opportunity += np.average(d[absent, j], weights=freq[absent])
            actual = d[history, j] @ missing[history, j]
            np.testing.assert_allclose(
                fields[2:, k], [ei, opportunity - ei, actual - opportunity], atol=2e-7
            )


def main():
    ART.mkdir(parents=True, exist_ok=True)
    check_local_catalog()
    rng = np.random.default_rng(9741)
    x = sparse.csr_matrix(rng.random((32, 88)) < 0.15, dtype=np.float32)
    x = sparse.hstack([x, sparse.csr_matrix((32, 6), dtype=np.float32)]).tocsr()
    warm = x.getnnz(axis=0) > 0
    n = x.shape[1]
    ridge = 7
    gram = (x.T @ x).toarray()
    graph = restricted(walk(x, 1), x.getnnz(axis=0), 0.5, 0)
    item_degree = np.maximum(1, x.getnnz(axis=0))
    context_degree = np.maximum(1, x.getnnz(axis=1))
    graph_ref = ((x.toarray().T / context_degree) @ x.toarray()) / item_degree[:, None]
    np.fill_diagonal(graph_ref, 0)
    np.testing.assert_allclose(graph.toarray(), graph_ref / np.sqrt(item_degree), atol=2e-7)
    nonnegative, _, _ = solve(x, (x.T @ x).tocsr(), ridge, tolerance=1e-8)
    observed = x.toarray().astype(float)
    for j in (0, 10, 20):
        other = np.arange(n) != j
        design = np.vstack([observed[:, other], np.sqrt(ridge) * np.eye(n - 1)])
        rhs = np.r_[observed[:, j], np.zeros(n - 1)]
        expected, _ = optimize.nnls(design, rhs)
        np.testing.assert_allclose(nonnegative.toarray()[other, j], expected, atol=2e-7)
    precision = np.linalg.inv(gram + np.eye(n) * ridge)
    exact = -precision / precision.diagonal()
    np.fill_diagonal(exact, 0)
    for dual in (True, False):
        base = x @ x.T if dual else x.T @ x
        result = np.vstack([b for _, b in target_blocks(x, inverse(base.toarray(), ridge), dual, 5)]).T
        np.testing.assert_allclose(result, exact, atol=3e-8)
    f = sparse.csr_matrix(rng.random((16, n)) < 0.09, dtype=np.float32)
    h = f.copy()
    y = f.copy()
    y.data.fill(0)
    y.data[y.indptr[:-1]] = 1
    y.eliminate_zeros()
    h = (h - y).tocsr()
    zero = sparse.csr_matrix(f.shape)
    fold = Fold(h, y, zero, zero, np.arange(len(f.indptr) - 1))
    shifted = exact - np.minimum(0, exact.min(axis=1))[:, None]
    np.fill_diagonal(shifted, 0)
    for a, b, seen in zip(h @ shifted, h @ exact, h.toarray().astype(bool)):
        np.testing.assert_allclose((a - b)[~seen], (a - b)[~seen][0], atol=1e-12)
    with TemporaryDirectory(dir=ART) as temp:
        folder = Path(temp)
        sparse.save_npz(folder / "fit-full.npz", x)
        path = fit(folder, "full", ridge)
        stored = np.load(path)
        np.testing.assert_allclose(stored.T, exact[np.ix_(warm, warm)], atol=3e-8)
        for density in ("full", "p01"):
            weights = exact.astype(np.float32)
            if density == "p01":
                threshold = cutoff(stored, n)
                keep = abs(weights) >= np.quantile(abs(weights), 0.99)
                assert np.array_equal(keep, abs(weights) >= threshold)
                weights[~keep] = 0
            with components(folder, "full", ridge, density, fold, True, True) as comp:
                d = np.maximum(-weights, 0)
                freq = x.getnnz(axis=0)
                buckets = np.floor(np.log2(np.maximum(1, freq))).astype(int)
                direct = d * (gram > 0)
                np.testing.assert_allclose(comp.direct, h @ direct, atol=3e-7)
                for j in range(n):
                    for g, mu in enumerate(comp.means[:, j]):
                        group = (buckets == g) & (freq > 0) & (np.arange(n) != j)
                        expected = np.average(d[group, j], weights=freq[group]) if group.any() else 0
                        np.testing.assert_allclose(mu, expected, atol=5e-8)
                    if warm[j]:
                        mask = d[:, j] > 0
                        reconstructed = np.zeros(n)
                        for g in np.unique(buckets[mask]):
                            group = mask & (buckets == g)
                            reconstructed[group] = np.average(d[group, j], weights=freq[group])
                        np.testing.assert_allclose(comp.support[:, j], h @ reconstructed, atol=2e-7)
                pairs = [(-1, -1), (0, 0), (1, 1), (-0.5, 1)]
                measured = measure(comp, fold, pairs, [3, 10])
                normalized = popularity_scores(comp, fold, freq, [(-1, 0), (1, 0)], [3, 10])
                np.testing.assert_allclose(normalized, measured[:, [0, 2]], atol=1e-12)
                for idx, (a, b) in enumerate(pairs):
                    base = comp.counts @ comp.means
                    scores = comp.positive + b * comp.magnitude + (a - b) * base
                    scores[h.nonzero()] = -np.inf
                    rank = np.argsort(-scores, kind="stable")[:, :10]
                    rel = np.take_along_axis(y.toarray(), rank, axis=1)
                    # One held-out positive per user.
                    np.testing.assert_allclose(
                        measured[:, idx, 1, 0], rel @ (1 / np.log2(np.arange(10) + 2))
                    )
                path_values = measure_paths(comp, fold, -1, [(-1, -1)], [3, 10])
                np.testing.assert_allclose(path_values[:, 0], measured[:, 0], atol=1e-12)
            if density == "p01":
                check_missing_pattern(folder, fold, x, gram, weights, ridge)
    with TemporaryDirectory(dir=ART) as temp:
        folder = Path(temp)
        items = np.arange(256)
        rows = np.tile(items, 2)
        cols = np.r_[items, (items + 1) % len(items)]
        chain = sparse.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)))
        sparse.save_npz(folder / "fit-full.npz", chain)
        trained = (chain.T @ chain).toarray().astype(float)
        direct = trained.copy()
        np.fill_diagonal(direct, 0)
        hop = direct @ direct
        np.fill_diagonal(hop, 0)
        for gated in (True, False):
            path = construct(folder, gated)
            z = np.load(path)
            meta = json.loads(path.with_suffix(".json").read_text())
            ii, jj = np.nonzero(z < 0)
            np.testing.assert_allclose(-z[ii, jj] / meta["scale"], hop[ii, jj])
            assert meta["direct"] + len(ii) == meta["slots"]
            if gated:
                np.testing.assert_allclose(np.maximum(z, 0), direct)
                assert np.all(direct[ii, jj] == 0)
        ridge = 1e6
        inv = np.linalg.inv(trained + np.eye(len(trained)) * ridge)
        b = -inv / inv.diagonal()
        np.fill_diagonal(b, 0)
        np.testing.assert_allclose(ridge**2 * np.maximum(-b, 0), hop * (direct == 0), atol=1e-5)
    print(
        "Verified primal/dual EASE, row shifts, cold targets, pruning, conditional means, support, direct paths and tied top-k ranks."
    )


if __name__ == "__main__":
    main()
