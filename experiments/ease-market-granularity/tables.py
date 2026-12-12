"""Training-only projections of a directed item table. Rows are history items."""

from dataclasses import dataclass

import numpy as np
from common import CACHE
from references import MARGIN_CHAINS, YELP_REF, classes, pool
from scipy import sparse
from scoring import membership


def degree_reference(scorer, name="pilot"):
    base = CACHE.parent / "ease-activity-null"
    if name == "pilot":
        files = [base / f"null-{seed}.npz" for seed in (121001, 121002, 121003, 121004)]
    elif name == "margins":
        files = [base / "chain-length" / f"{seed}-128.npz" for seed in (61103, 61104, 61123, 61124)]
    else:
        raise ValueError(name)
    tables = []
    for path in files:
        with np.load(path) as f:
            np.testing.assert_array_equal(scorer.degree, f["degree"])
            tables.append(f["mean"])
    return np.mean(tables, axis=0)


def item_classes(freq, market, *, coarse=False):
    counts = freq.copy()
    if coarse:
        mask = counts > 0
        counts[mask] = np.floor(np.log2(counts[mask])).astype(int) + 1
    warm, pairs, labels, sizes = classes(counts, market)
    codes = np.full(len(counts), -1, np.int32)
    codes[warm] = labels
    return codes, pairs, sizes


@dataclass
class GroupTable:
    """Collapse source histories, multiply by a table, then optionally expand target classes."""

    codes: np.ndarray
    table: np.ndarray | sparse.csr_matrix
    target_groups: bool = False

    def __post_init__(self):
        self.active = np.flatnonzero(self.codes >= 0)
        groups = self.codes[self.active]
        self.membership = sparse.csr_matrix(
            (np.ones(len(groups), np.float32), (self.active, groups)),
            shape=(len(self.codes), self.table.shape[0]),
        )

    def score(self, h):
        raw = (h @ self.membership) @ self.table
        if sparse.issparse(raw):
            raw = raw.toarray()
        if not self.target_groups:
            return np.ascontiguousarray(raw, dtype=np.float32)
        result = np.zeros(h.shape, np.float32)
        result[:, self.active] = raw[:, self.codes[self.active]]
        return result


def market_reference(freq, market, length, chains=MARGIN_CHAINS, directory=YELP_REF):
    groups, pairs, _ = item_classes(freq, market)
    return GroupTable(groups, pool(directory, chains, length, pairs), True)


def empirical_cell_mean(magnitude, codes):
    active = np.flatnonzero(codes >= 0)
    counts = np.bincount(codes[active])
    group = membership(codes[active], np.ones(len(active), float))
    sums = ((group @ magnitude[active][:, active]) @ group.T).toarray()
    for i, size in enumerate(counts):
        denom = counts * size
        denom[i] -= size
        sums[i] = np.divide(sums[i], denom, out=np.zeros(len(counts)), where=denom > 0)
    return GroupTable(codes, sums.astype(np.float32), True)


def source_mean(magnitude, codes, weights, exclude=None):
    """Weighted least-squares source-tying on off-diagonal entries, including zeros.

    When exclude is the positive support, those structural zeros do not enter
    the denominator. The caller must mask their predictions at serving time.
    """
    active = np.flatnonzero(codes >= 0)
    g = membership(codes[active], np.asarray(weights[active], np.float64))
    totals = np.asarray(g.sum(axis=1)).ravel()
    result = (g @ magnitude[active]).tocsr()
    result.sort_indices()
    forbidden = None
    if exclude is not None:
        support = exclude[active].astype(bool)
        forbidden = (g @ support).tocsr()
        forbidden.sort_indices()
    for i, (start, end) in enumerate(zip(result.indptr[:-1], result.indptr[1:])):
        j = result.indices[start:end]
        denom = totals[i] - np.where(codes[j] == i, weights[j], 0.0)
        if forbidden is not None and len(j):
            row = forbidden.getrow(i)
            denom -= np.asarray(row[:, j].toarray()).ravel()
        if np.any(denom <= 0):
            raise ValueError("Nonzero magnitude with no eligible source")
        result.data[start:end] /= denom
    return GroupTable(codes, result.astype(np.float32))


def subtract_at_support(projection, support):
    """Corrections share the sparse support's positions and can be fused into its values."""
    coo = support.tocoo(copy=False)
    assert np.all(projection.codes[coo.row] >= 0)
    values = np.asarray(projection.table[projection.codes[coo.row], coo.col]).ravel()
    matrix = sparse.csr_matrix((values, (coo.row, coo.col)), shape=support.shape)
    matrix.eliminate_zeros()
    return matrix


def project_at_groups(freq, codes, h, table):
    warm = np.flatnonzero(freq)
    hist = membership(codes, np.ones(len(codes), np.float32))
    reduced = (h[:, warm] @ hist.T) @ np.asarray(table, np.float32)
    out = np.zeros(h.shape, np.float32)
    out[:, warm] = reduced[:, codes]
    return out


def check_means():
    rng = np.random.default_rng(121213)
    n = 41
    values = rng.integers(-3, 5, (n, n)).astype(np.float32)
    np.fill_diagonal(values, 0)
    values[-1, :] = values[:, -1] = 0
    positive = sparse.csr_matrix(np.maximum(values, 0))
    m = sparse.csr_matrix(np.maximum(-values, 0))
    codes = np.r_[rng.integers(0, 9, n - 2), 9, -1]
    weights = rng.integers(1, 11, n)
    h = sparse.csr_matrix(rng.random((9, n)) < 0.2, dtype=np.float32)
    for exclude in (None, positive):
        q = source_mean(m, codes, weights, exclude)
        estimate = q.score(h)
        if exclude is not None:
            estimate -= (h @ subtract_at_support(q, positive)).toarray()
        direct = np.zeros_like(values)
        for i in range(n - 1):
            for j in range(n):
                if i == j or (exclude is not None and values[i, j] > 0):
                    continue
                same = (codes == codes[i]) & (np.arange(n) != j)
                if exclude is not None:
                    same &= values[:, j] <= 0
                if same.any():
                    direct[i, j] = np.average(
                        np.maximum(0, -values[same, j]), weights=weights[same]
                    )
        eligible = h.toarray() == 0
        np.testing.assert_allclose((h @ direct)[eligible], estimate[eligible], atol=3e-6)
    a = empirical_cell_mean(m, codes)
    for i in range(10):
        for j in range(10):
            mask = (codes[:, None] == i) & (codes[None, :] == j) & ~np.eye(n, dtype=bool)
            u = np.maximum(-values[mask], 0)
            np.testing.assert_allclose(a.table[i, j], u.mean() if u.size else 0.0)
    print("Both source projections and the distinct-pair class table match exhaustive averages.")


if __name__ == "__main__":
    check_means()
