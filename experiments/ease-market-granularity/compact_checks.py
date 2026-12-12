"""Independent small-matrix checks of tied means, selection budgets and fusion."""

from types import SimpleNamespace

import numpy as np
from arms import group_branch
from compact import corrected, deletion_scores, head_mask, prune_negative, selected
from scipy import sparse


def main():
    rng = np.random.default_rng(121214)
    n = 97
    raw = rng.integers(-5, 12, (n, n)).astype(np.float32)
    np.fill_diagonal(raw, 0)
    m = np.maximum(-raw, 0)
    positive = np.maximum(raw, 0)
    weights = rng.integers(1, 71, n)
    groups = rng.integers(0, 11, n)
    sc = SimpleNamespace(
        negative=sparse.csr_matrix(m), positive=sparse.csr_matrix(positive), freq=weights
    )
    q = group_branch(sc, groups, reuse=True)
    gains = deletion_scores(sc, groups, q.groups)
    for idx in rng.choice(len(gains), 400, False):
        i = np.searchsorted(sc.negative.indptr, idx, side="right") - 1
        j = sc.negative.indices[idx]
        active = (groups == groups[i]) & (positive[:, j] == 0) & (np.arange(n) != j)
        before = loss(m[:, j], weights, active)
        active[i] = False
        after = loss(m[:, j], weights, active)
        np.testing.assert_allclose(gains[idx], before - after, atol=0.0003, rtol=1.0e-5)
    keep = 413
    for kind in ("abs", "weighted", "rows", "wanda"):
        retained = prune_negative(sc, kind, keep)
        assert retained.nnz == keep and (retained != retained.sign().multiply(sc.negative)).nnz == 0
    kept = selected(sc.negative, head_mask(gains, keep))
    h = sparse.csr_matrix(rng.random((41, n)) < 0.15, dtype=np.float32)
    eligible = h.toarray() == 0
    for reuse in (False, True):
        final = corrected(sc, groups, kept, reuse=reuse)
        estimates = final.groups.table.toarray()[groups] + final.explicit.toarray()
        direct = np.zeros_like(m)
        for j in range(n):
            selected_pairs = kept[:, j].toarray().ravel() > 0
            known = selected_pairs | ((positive[:, j] > 0) & reuse)
            direct[known, j] = m[known, j]
            for g in np.unique(groups):
                ids = (groups == g) & ~known & (np.arange(n) != j)
                if ids.any():
                    direct[ids, j] = np.average(m[ids, j], weights=weights[ids])
        np.fill_diagonal(estimates, 0)
        np.testing.assert_allclose(estimates, direct, atol=1e-6)
        coefficient = -1.25
        fused = (
            h @ (sc.positive + coefficient * final.explicit)
        ).toarray() + coefficient * final.groups.score(h)
        np.testing.assert_allclose(
            fused[eligible], (h @ (positive + coefficient * direct))[eligible], atol=3.0e-5
        )
    print("Deletion gains, degree weights, exact counts, refits and fused scores verified.")


def loss(v, w, active):
    if not active.any():
        return 0.0
    mean = np.average(v[active], weights=w[active])
    return np.dot(w[active], (v[active].astype(float) - mean) ** 2)


if __name__ == "__main__":
    main()
