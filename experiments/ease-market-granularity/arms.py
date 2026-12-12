"""Controlled negative-branch replacements. No labels enter construction."""

from dataclasses import dataclass

import numpy as np
from common import array_hash
from scipy import sparse
from tables import (
    GroupTable,
    item_classes,
    source_mean,
    subtract_at_support,
)


def permute_markets(market, freq, seed, coarse=False):
    """Known item labels are permuted once per catalog, with cold items in their own stratum."""
    rng = np.random.default_rng(seed)
    codes = freq.copy()
    if coarse:
        warm = freq > 0
        codes[warm] = np.floor(np.log2(freq[warm])).astype(int) + 1
    shuffled = market.copy()
    for k in np.unique(codes):
        ids = np.flatnonzero((codes == k) & (market >= 0))
        shuffled[ids] = rng.permutation(market[ids])
    return shuffled


def groups_for(label, freq, market):
    if label == "octave":
        market = np.zeros_like(market)
    if label == "market":
        return item_classes((freq > 0).astype(int), market)[0]
    if label == "degree":
        return item_classes(freq, np.zeros_like(market))[0]
    return item_classes(freq, market, coarse=label != "exact")[0]


def pool_small(codes, freq, minimum=8):
    """Route small classes to a common popularity backoff. Merge undersized backoffs too."""
    active = np.flatnonzero(freq > 0)
    c = codes[active]
    w = freq[active].astype(float)
    size = np.bincount(c)
    eff = np.bincount(c, weights=w) ** 2 / np.maximum(1, np.bincount(c, weights=w * w))
    small = (eff[c] < minimum + 1) | (size[c] < minimum + 1)
    c[small] = int(c.max()) + 1 + np.floor(np.log2(w[small])).astype(np.int32)
    # Merge residual backoffs with the nearest populated popularity group.
    for group in np.unique(c[small])[::-1]:
        mask = c == group
        if not mask.any():
            continue
        if w[mask].sum() ** 2 / np.dot(w[mask], w[mask]) < minimum + 1 or mask.sum() < minimum + 1:
            others = np.unique(c[small & (c != group)])
            if not len(others):
                others = np.unique(c[~small])
            if len(others):
                c[mask] = others[np.argmin(abs(others - group))]
    safe = np.full(len(freq), -1, np.int32)
    safe[active] = np.unique(c, return_inverse=True)[1]
    assert min(np.bincount(safe[active])) >= minimum + 1
    return safe


@dataclass
class Branch:
    """A shareable table plus sparse pair corrections, both in native units."""

    groups: GroupTable | None = None
    explicit: sparse.csr_matrix | None = None
    factors: tuple | None = None

    def score(self, h):
        result = self.groups.score(h) if self.groups is not None else None
        if self.explicit is not None:
            detail = (h @ self.explicit).toarray()
            result = detail if result is None else result + detail
        if self.factors is not None:
            a, b = self.factors
            extra = (h @ a) @ b
            result = extra if result is None else result + extra
        return np.ascontiguousarray(result, dtype=np.float32)


def group_branch(sc, codes, *, weighted=True, reuse=False):
    """Fit the per-cell intercept either everywhere or only outside known positive entries."""
    mask = sc.positive if reuse else None
    weights = sc.freq if weighted else np.ones_like(sc.freq)
    q = source_mean(sc.negative, codes, weights, mask)
    return Branch(q, -subtract_at_support(q, mask) if reuse else None)


def target_mean(sc, codes):
    q = source_mean(sc.negative.T.tocsr(), codes, np.ones_like(sc.freq))
    return q


def target_score(projection, h):
    grouped = (h @ projection.table.T).toarray()
    scores = np.zeros(h.shape, np.float32)
    scores[:, projection.active] = grouped[:, projection.codes[projection.active]]
    return scores


def source_diagnostics(sc, codes, h):
    """Potential identity exposure for a source class after excluding candidate j."""
    active = np.flatnonzero(codes >= 0)
    group = codes[active]
    weights = sc.freq[active].astype(float)
    sizes = np.bincount(group)
    mass = np.bincount(group, weights=weights)
    squares = np.bincount(group, weights=weights**2)
    effective = mass**2 / np.maximum(squares, 1)
    exposures = h.getnnz(axis=0)
    # Count appearances of source i for which candidate j is not also masked.
    coo = sc.negative.tocoo(copy=False)
    together = (h.T @ h).tocsr()
    masked = np.asarray(together[coo.row, coo.col]).ravel()
    g = codes[coo.row]
    same = g == codes[coo.col]
    n = sizes[g] - same
    influence = (exposures[coo.row] - masked) * coo.data.astype(float)
    self_weight = sc.freq[coo.col].astype(float) * same
    actual_eff = (mass[g] - self_weight) ** 2 / np.maximum(squares[g] - self_weight**2, 1)
    return {
        "groups": len(sizes),
        "singletons": int((sizes == 1).sum()),
        "source_share_singleton": exposures[active[sizes[group] == 1]].sum()
        / exposures[active].sum(),
        "source_share_eff_lt8": exposures[active[effective[group] < 8]].sum()
        / exposures[active].sum(),
        "mass_singleton": float(influence[n == 1].sum() / influence.sum()),
        "mass_le5": float(influence[n <= 5].sum() / influence.sum()),
        "mass_eff_lt8": float(influence[actual_eff < 8].sum() / influence.sum()),
        "codes_sha256": array_hash(codes),
    }
