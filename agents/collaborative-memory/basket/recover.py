"""Certify a submultiset of binary baskets from a count Gram matrix alone."""

from collections import Counter, deque

import numpy as np
from scipy import sparse


def incidence(baskets, width):
    indptr = np.zeros(len(baskets) + 1, dtype=int)
    indptr[1:] = np.cumsum(list(map(len, baskets)))
    idx = np.fromiter((j for basket in baskets for j in basket), int)
    data = np.ones(len(idx), dtype=np.int32)
    return sparse.csr_matrix((data, idx, indptr), shape=(len(baskets), width))


def count(baskets, width):
    x = incidence(baskets, width)
    return (x.T @ x).toarray()


def peel(gram):
    """Return forced rows at initialization and their full peeling closure."""
    g = gram.copy()
    counts = g.diagonal()
    queue = deque(np.flatnonzero(counts == 1))
    initial = len(queue)
    first = 0
    recovered = []
    while queue:
        item = queue.popleft()
        if counts[item]:
            basket = np.flatnonzero(g[item])
            assert np.all(g[item, basket] == 1)
            g[np.ix_(basket, basket)] -= 1
            queue.extend(basket[counts[basket] == 1])
            recovered.append(tuple(basket))
            first += int(initial > 0)
        initial -= 1
    return first, recovered, g


def check_recovery(source, recovered):
    assert not (Counter(recovered) - Counter(source))


def mass(baskets):
    n = np.array(list(map(len, baskets)), dtype=np.int64)
    return np.array([len(baskets), n.sum(), (n * (n-1) // 2).sum(),
                     (n * (n-1) * (n-2) // 6).sum()])


def encode(records):
    codes = {s for r in records for s in r[-1]}
    lookup = {s: i for i, s in enumerate(sorted(codes))}
    return lookup, [tuple(lookup[s] for s in r[-1]) for r in records]
