"""Structured replacements for the EASE negative bank and matched pruning controls."""

from dataclasses import dataclass, field

import numpy as np
from arms import Branch, group_branch, groups_for, permute_markets, pool_small
from common import CACHE, array_hash, save_arrays
from markets import seed_for
from scipy import sparse
from scoring import membership
from tables import source_mean, subtract_at_support


def head_mask(values, keep):
    """Deterministic exact budget, ties in CSR (source, candidate) order."""
    if keep >= len(values):
        return np.ones(len(values), bool)
    if keep <= 0:
        return np.zeros(len(values), bool)
    k = len(values) - keep
    cut = np.partition(values, k)[k]
    chosen = values > cut
    chosen[np.flatnonzero(values == cut)[: keep - int(chosen.sum())]] = True
    return chosen


def selected(matrix, mask):
    result = matrix.copy()
    result.data[~mask] = 0
    result.eliminate_zeros()
    return result


def capped_rows(matrix, scores, budget):
    """Same global edge count, split as evenly as capacities permit across nonempty rows."""
    sizes = np.diff(matrix.indptr)
    counts = np.bincount(sizes)
    access = np.cumsum(counts[::-1])[::-1]
    cost = np.cumsum(access[1:], dtype=np.int64)
    k = np.searchsorted(cost, budget, side="right")
    left = int(budget - (cost[k - 1] if k else 0))
    row_quota = np.minimum(sizes, k)
    if left > 0:
        rng = np.random.default_rng(70417)
        row_quota[rng.choice(np.flatnonzero(sizes > k), left, replace=False)] += 1
    mask = np.ones(matrix.nnz, bool)
    for i in np.flatnonzero(row_quota < sizes):
        sl = slice(matrix.indptr[i], matrix.indptr[i + 1])
        mask[sl] = head_mask(scores[sl], row_quota[i])
    assert mask.sum() == budget
    return mask


def prune_negative(sc, kind, keep):
    m = sc.negative
    if kind == "abs":
        mask = head_mask(m.data, keep)
    elif kind == "rows":
        mask = capped_rows(m, m.data, keep)
    elif kind == "wanda":
        t = m.T.tocsr()
        importance = t.data * np.sqrt(sc.freq[t.indices])
        return selected(t, capped_rows(t, importance, keep)).T.tocsr()
    elif kind == "weighted":
        weight = np.repeat(sc.freq, np.diff(m.indptr))
        mask = head_mask(m.data * np.sqrt(weight), keep)
    else:
        raise ValueError(kind)
    return selected(m, mask)


def deletion_scores(sc, groups, q, leverage=True):
    """Initial weighted SSE reduction when retaining one negative entry as an exception."""
    m = sc.negative
    w = sc.freq.astype(float)
    valid = np.flatnonzero(groups >= 0)
    g = membership(groups[valid], w[valid])
    totals = np.asarray(g.sum(axis=1)).ravel()
    excluded = (g @ sc.positive[valid].astype(bool)).tocsr()
    gains = np.zeros(m.nnz, np.float64)
    # Candidate-specific denominators exclude all positive support and the diagonal.
    for i in np.flatnonzero(np.diff(m.indptr)):
        sl = slice(m.indptr[i], m.indptr[i + 1])
        j = m.indices[sl]
        row = groups[i]
        means = np.asarray(q.table[row, j].toarray()).ravel()
        gains[sl] = w[i] * (m.data[sl].astype(float) - means) ** 2
        if leverage:
            mass = (
                totals[row]
                - np.where(groups[j] == row, w[j], 0.0)
                - excluded[row, j].toarray().ravel()
            )
            assert np.all(mass >= w[i])
            gains[sl] *= np.divide(mass, mass - w[i], out=np.zeros(len(j)), where=mass > w[i])
    return gains


def corrected(sc, groups, kept, *, reuse=True, refit=True, weighted=True):
    """Emulate a group score on the complement, exact positives and kept negatives elsewhere."""
    mask = sc.positive + kept if reuse else kept
    weights = sc.freq if weighted else np.ones_like(sc.freq)
    if refit:
        q = source_mean(sc.negative - kept, groups, weights, mask)
    else:
        q = source_mean(sc.negative, groups, weights, sc.positive if reuse else None)
    correction = kept - subtract_at_support(q, mask)
    correction.eliminate_zeros()
    return Branch(q, correction.tocsr())


def cyclic_svd(matrix, rank, seed, power=3):
    """Randomized subspace iteration followed by an exact SVD on the small projected matrix."""
    rng = np.random.default_rng(seed)
    random = rng.standard_normal(
        (matrix.shape[1], min(rank + 12, min(matrix.shape))), dtype=np.float32
    )
    basis = np.linalg.qr(matrix @ random, mode="reduced")[0]
    for _ in range(power):
        dual = np.linalg.qr(matrix.T @ basis, mode="reduced")[0]
        basis = np.linalg.qr(matrix @ dual, mode="reduced")[0]
    b = (matrix.T @ basis).T
    u, s, v = np.linalg.svd(b, full_matrices=False)
    return np.ascontiguousarray(basis @ u[:, :rank] * s[:rank], np.float32), np.ascontiguousarray(
        v[:rank], np.float32
    )


def normalize(x):
    norm = np.linalg.norm(x, axis=1, keepdims=True)
    return x / np.where(norm > 0, norm, 1)


def cluster(vectors, k, seed, steps=15):
    """Spherical k-means on training-only item representations."""
    rng = np.random.default_rng(seed)
    x = normalize(vectors)
    centers = x[rng.choice(len(x), k, replace=False)]
    groups = np.zeros(len(x), np.int32)
    for _ in range(steps):
        for start in range(0, len(x), 2048):
            groups[start : start + 2048] = (x[start : start + 2048] @ centers.T).argmax(1)
        assignment = sparse.csr_matrix(
            (np.ones(len(x), np.float32), (groups, np.arange(len(x)))), shape=(k, len(x))
        )
        centers = normalize(assignment @ x)
    return np.unique(groups, return_inverse=True)[1].astype(np.int32)


def learned_groups(x, sc, source, k):
    """One item partition either from normalized visits or from the negative teacher."""
    if source == "visits":
        rows = np.maximum(x.getnnz(axis=1), 1).astype(np.float32)
        cols = np.maximum(sc.freq, 1).astype(np.float32)
        view = x.multiply((rows**-0.5)[:, None]).multiply(cols**-0.5).T.tocsr()
    elif source == "negative":
        view = sc.negative
    else:
        raise ValueError(source)
    u, _ = cyclic_svd(view, 48, 48121)
    out = np.full(x.shape[1], -1, np.int32)
    out[sc.warm] = cluster(u[sc.warm], k, seed_for(60, k))
    return out


def complete_markets(x, market):
    """Fill unknown labels by aggregated within-profile votes, using training only."""
    known = np.flatnonzero(market >= 0)
    unknown = np.flatnonzero(market < 0)
    if not len(unknown):
        return market.copy()
    labels = membership(market[known], np.ones(len(known), np.float32))
    visits = x[:, known] @ labels.T
    total = np.asarray(visits.sum(1)).ravel()
    votes = visits.multiply((1.0 / np.maximum(total, 1))[:, None])
    strength = (x[:, unknown].T @ votes).toarray()
    result = market.copy()
    inferred = strength.argmax(1)
    inferred[strength.max(1) == 0] = -1
    result[unknown] = inferred
    return result


@dataclass
class Encoder:
    """Training context shared across competing representations for one empirical fit."""

    name: str
    x: sparse.csr_matrix
    sc: object
    market: np.ndarray
    partitions: dict = field(default_factory=dict)

    def labels(self, key):
        if key in self.partitions:
            return self.partitions[key]
        if key.startswith(("visits", "negative")):
            method, k = key.split("-")
            path = CACHE / self.name / "basis" / f"{key}.npz"
            signature = array_hash(self.x.indptr, self.x.indices, self.sc.negative.data)
            if path.exists():
                with np.load(path) as f:
                    assert str(f["signature"]) == signature
                    groups = f["groups"]
            else:
                groups = learned_groups(self.x, self.sc, method, int(k))
                save_arrays(path, groups=groups, signature=signature)
        elif key == "impute":
            groups = complete_markets(self.x, self.market)
        elif key == "random":
            groups = permute_markets(self.market, self.sc.freq, 12027)
        else:
            groups = self.market
        self.partitions[key] = groups
        return groups

    def codes(self, key):
        if key in ("degree", "exact", "market", "octave"):
            return groups_for(key, self.sc.freq, self.market)
        if key.endswith("-plain"):
            spatial = self.labels(key[:-6])
            return groups_for("market", self.sc.freq, spatial)
        if key not in (
            "backoff",
            "impute",
            "random",
            "both",
            "grid",
            "category",
        ) and not key.startswith(("visits-", "negative-")):
            raise ValueError(key)
        spatial = self.labels(key)
        if key in ("category", "grid"):
            with np.load(CACHE / self.name / "catalog.npz") as data:
                if key == "category":
                    spatial = data["category"]
                else:
                    from geo_cohorts import grid_cells

                    spatial = grid_cells(data["coords"], 0.5)
        groups = groups_for("both", self.sc.freq, spatial)
        if key in ("backoff", "impute", "random") or key.startswith(
            ("visits", "negative", "grid", "category")
        ):
            groups = pool_small(groups, self.sc.freq)
        return groups

    def negative_budget(self, fraction):
        return round(self.sc.negative.nnz * fraction)

    def hierarchy(self, key):
        """Exact within-community links with a shared cross-community intercept."""
        sc = self.sc
        labels = self.labels(key)
        codes = groups_for("both", sc.freq, labels)
        m = sc.negative.tocoo(copy=False)
        same = (labels[m.row] == labels[m.col]) & (labels[m.row] >= 0)
        within = selected(sc.negative, same)
        projected = source_mean(sc.negative - within, codes, sc.freq)
        # For known within-community cells, leave the shared table empty.
        return Branch(projected, within)

    def exceptions(self, key, fraction, criterion, *, refit=True):
        sc = self.sc
        codes = self.codes(key)
        initial = group_branch(sc, codes, reuse=True)
        if criterion == "abs":
            score = sc.negative.data
        elif criterion in ("leave", "residual"):
            score = deletion_scores(sc, codes, initial.groups, leverage=criterion == "leave")
        else:
            raise ValueError(criterion)
        # Match a CSR budget in bytes (uint16 column, float32 coefficient). Using
        # the initial table is conservative because refitting can empty cells.
        overhead = (
            initial.groups.table.nnz * 6 + initial.groups.table.indptr.nbytes + 2 * len(codes)
        )
        keep = max(0, self.negative_budget(fraction) - int(np.ceil(overhead / 6)))
        if not keep:
            return initial
        exact = selected(sc.negative, head_mask(score, keep))
        return corrected(sc, codes, exact, refit=refit)

    def build(self, spec):
        sc = self.sc
        kind, *options = spec.split(":")
        if kind == "full":
            return Branch(explicit=sc.negative)
        if kind == "support":
            constant = sc.negative.copy()
            if options[0] == "mean":
                constant.data.fill(constant.data.mean(dtype=float))
            else:
                sums = np.asarray(constant.sum(axis=0, dtype=np.float64)).ravel()
                average = sums / np.maximum(1, constant.getnnz(axis=0))
                constant.data[:] = average[constant.indices]
            return Branch(explicit=constant)
        if kind == "group":
            codes = self.codes(options[0])
            return group_branch(sc, codes, weighted=options[0] != "exact", reuse="reuse" in options)
        if kind == "exceptions":
            return self.exceptions(
                options[0], float(options[1]), options[2], refit="initial" not in options
            )
        if kind == "within":
            return self.hierarchy(options[0])
        if kind == "prune":
            return Branch(
                explicit=prune_negative(sc, options[0], self.negative_budget(float(options[1])))
            )
        if kind == "rank":
            rank = int(options[0])
            left, right = cyclic_svd(sc.negative, rank, 17049)
            left[sc.freq == 0] = 0
            right[:, sc.freq == 0] = 0
            return Branch(factors=(left, right))
        raise ValueError(spec)
