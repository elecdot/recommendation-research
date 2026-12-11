"""Construct and split binary profiles using only labeled degrees and random seeds."""

from hashlib import sha256
from heapq import heapify, heappop, heappush

import numpy as np
from scipy import sparse


def realize(rows, columns, seed):
    """Greedy bipartite realization, with independently randomized ties on both sides."""
    rows = np.asarray(rows, dtype=np.int32)
    columns = np.asarray(columns, dtype=np.int32)
    assert rows.sum() == columns.sum()
    rng = np.random.default_rng(seed)
    order = np.lexsort((rng.permutation(len(rows)), -rows))
    ties = rng.permutation(len(columns))
    heap = [(-int(columns[j]), int(ties[j]), int(j)) for j in np.flatnonzero(columns)]
    heapify(heap)
    indptr = np.r_[0, np.cumsum(rows)].astype(np.int32)
    indices = np.empty(indptr[-1], np.int32)
    for i in order:
        chosen = [heappop(heap) for _ in range(rows[i])]
        indices[indptr[i] : indptr[i + 1]] = sorted(j for _, _, j in chosen)
        for left, tie, j in chosen:
            if left < -1:
                heappush(heap, (left + 1, tie, j))
    assert not heap
    matrix = sparse.csr_matrix(
        (np.ones(len(indices), np.float32), indices, indptr),
        shape=(len(rows), len(columns)),
    )
    check_margins(matrix, rows, columns)
    return matrix


def check_margins(x, rows, columns):
    assert x.has_canonical_format and np.all(x.data == 1)
    np.testing.assert_array_equal(x.getnnz(axis=1), rows)
    np.testing.assert_array_equal(x.getnnz(axis=0), columns)


def digest_matrix(x):
    h = sha256()
    for array in (x.shape, x.indptr, x.indices):
        h.update(np.asarray(array, dtype="<i8").tobytes())
    return h.hexdigest()


def split_profiles(union, history_sizes, seed):
    """Mask a uniform fixed-size subset of each synthetic profile as its input history."""
    rng = np.random.default_rng(seed)
    mask = np.zeros(union.nnz, dtype=bool)
    for i, size in enumerate(history_sizes):
        start, stop = union.indptr[i : i + 2]
        mask[start + rng.choice(stop - start, size=int(size), replace=False)] = True
    parts = []
    for take in (mask, ~mask):
        part = union.copy()
        part.data[:] = take
        part.eliminate_zeros()
        parts.append(part)
    history, targets = parts
    np.testing.assert_array_equal(history.getnnz(axis=1), history_sizes)
    assert history.multiply(targets).nnz == 0 and (history + targets != union).nnz == 0
    return history, targets
