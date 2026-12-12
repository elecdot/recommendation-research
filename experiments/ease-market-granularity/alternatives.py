"""Competing structural explanations and deployable substitutes for the negative matrix."""

from dataclasses import dataclass

import numpy as np
from arms import Branch
from scipy import sparse
from scoring import membership
from tables import source_mean, subtract_at_support


def mass_by_cell(sc, codes, exclude, *, square=False):
    valid = np.flatnonzero(codes >= 0)
    weights = sc.freq[valid].astype(float)
    if square:
        weights **= 2
    g = membership(codes[valid], weights)
    mass = np.asarray(g.sum(1)).ravel()
    removed = (g @ exclude[valid].astype(bool)).tocsr()
    return mass, removed


def drop_small_cells(sc, q, exclude, minimum=8):
    """Omit cells with fewer than eight effective remaining eligible sources."""
    codes = q.codes
    matrix = q.table
    total, removed = mass_by_cell(sc, codes, exclude)
    squared, removed_sq = mass_by_cell(sc, codes, exclude, square=True)
    for g, (start, end) in enumerate(zip(matrix.indptr[:-1], matrix.indptr[1:])):
        if end == start:
            continue
        j = matrix.indices[start:end]
        same = np.where(codes[j] == g, sc.freq[j], 0).astype(float)
        first = total[g] - same - removed[g, j].toarray().ravel()
        second = squared[g] - same**2 - removed_sq[g, j].toarray().ravel()
        assert np.all(first > 0) and np.all(second > 0)
        matrix.data[start:end][first**2 < minimum * second] = 0
    matrix.eliminate_zeros()
    return q


def alternate_group(enc, src, mode):
    sc = enc.sc
    codes = enc.codes(src)
    if mode == "strict":
        empty = sparse.csr_matrix(sc.negative.shape, dtype=np.float32)
        q = source_mean(sc.negative, codes, sc.freq)
        return Branch(drop_small_cells(sc, q, empty))
    if mode == "strict_reuse":
        q = source_mean(sc.negative, codes, sc.freq, sc.positive)
        q = drop_small_cells(sc, q, sc.positive)
        return Branch(q, -subtract_at_support(q, sc.positive))
    if mode == "nonzero_mean":
        q = source_mean(sc.negative, codes, sc.freq, sc.positive)
        return Branch(q)
    if mode == "strict_broadcast":
        q = source_mean(sc.negative, codes, sc.freq, sc.positive)
        return Branch(drop_small_cells(sc,q,sc.positive))
    if mode in ("positive_ratio","density_ratio","positive_plain","density_plain"):
        numerator=sc.positive if mode.startswith("positive") else sc.positive.sign()
        q=source_mean(numerator,codes,sc.freq)
        if mode.endswith("_ratio"):
            rho=source_mean(sc.positive.sign(),codes,sc.freq)
            assert np.array_equal(rho.table.indptr,q.table.indptr)
            assert np.array_equal(rho.table.indices,q.table.indices)
            prob=rho.table.data
            q.table.data=np.divide(q.table.data,1-prob,out=np.zeros_like(prob),where=prob<1)
            q.table.eliminate_zeros()
        # Fixed constants place the probes on roughly the 256-ridge scale; no M lookup.
        q.table.data*=np.float32(.25 if mode.startswith("positive") else 1/1024)
        return Branch(q)
    if mode in ("mask_only","boost_only","residualized"):
        q=source_mean(sc.negative,codes,sc.freq,sc.positive)
        if mode=="mask_only":
            return Branch(explicit=subtract_at_support(q,sc.positive))
        plain=source_mean(sc.negative,codes,sc.freq)
        if mode=="boost_only":
            q.table=(q.table-plain.table).tocsr()
            q.table.eliminate_zeros()
            return Branch(q)
        return Branch(plain,-subtract_at_support(q,sc.positive))
    if mode == "cooc":
        cooc = (enc.x.T @ enc.x).tocsr()
        cooc.setdiag(0)
        cooc.eliminate_zeros()
        keep = sc.negative.multiply(cooc.astype(bool))
        q = source_mean(sc.negative - keep, codes, sc.freq, cooc)
        return Branch(q, -subtract_at_support(q, cooc))
    if mode == "ordinary_gate":
        q = source_mean(sc.negative, codes, sc.freq)
        return Branch(q, -subtract_at_support(q, sc.positive))
    if mode == "positive":
        mat = sc.positive
    elif mode == "binary":
        mat = sc.positive.sign()
    elif mode == "counts":
        mat = (enc.x.T @ enc.x).tocsr()
        mat.setdiag(0)
        mat.eliminate_zeros()
    else:
        raise ValueError(mode)
    # Normalize by training mass before pooling. No individual negative position is used.
    ratio = sc.negative.sum(dtype=float) / mat.sum(dtype=float)
    q = source_mean(mat, codes, sc.freq)
    q.table.data *= np.float32(ratio)
    return Branch(q, -subtract_at_support(q, sc.positive))


def mask_factor(sc, branch):
    left, right = branch.factors
    support = sc.positive.tocoo(copy=False)
    correction = np.empty(support.nnz, np.float32)
    for start in range(0, support.nnz, 32768):
        sl = slice(start, start + 32768)
        correction[sl] = -np.einsum("ij,ji->i", left[support.row[sl]], right[:, support.col[sl]])
    matrix = sparse.csr_matrix((correction, (support.row, support.col)), shape=support.shape)
    return Branch(explicit=matrix, factors=branch.factors)


@dataclass
class SecondStep:
    """Use the same positive graph for both passes. Previously seen pivots are eligible."""

    operator: sparse.csr_matrix
    pivots: int
    correction: sparse.csr_matrix | None = None

    def score(self, h):
        first = (h @ self.operator).tocsr()
        if self.pivots:
            first.sort_indices()
            for start, end in zip(first.indptr[:-1], first.indptr[1:]):
                if end - start <= self.pivots:
                    continue
                ids = np.argsort(-first.data[start:end], kind="stable")[self.pivots :]
                first.data[start + ids] = 0
            first.eliminate_zeros()
        final = (first @ self.operator).toarray()
        if self.correction is not None:
            final += (h @ self.correction).toarray()
        return np.ascontiguousarray(final, dtype=np.float32)


def second_step(sc, mode):
    p = sc.positive
    if mode == "mask":
        rows = []
        for start in range(0, p.shape[0], 256):
            piece = p[start : start + 256]
            rows.append((piece @ p).multiply(piece.astype(bool)).tocsr())
        return SecondStep(p, 0, -sparse.vstack(rows, format="csr"))
    return SecondStep(p, int(mode))


def build(enc, spec):
    name, *args = spec.split(":")
    if name == "alt":
        return alternate_group(enc, *args)
    if name == "rank_mask":
        return mask_factor(enc.sc, enc.build(f"rank:{args[0]}"))
    if name == "two":
        return second_step(enc.sc, args[0])
    if name == "market_null":
        raise ValueError("Use Context.null() for a fitted conditional reference")
    if name == "zero":
        return Branch(explicit=sparse.csr_matrix(enc.sc.negative.shape, dtype=np.float32))
    return enc.build(spec)
