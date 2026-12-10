"""Randomize labeled binary incidences conditionally on both degree sequences."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from random import Random

import numpy as np
from scipy import sparse


def allocation(first, second, chosen):
    common = first & second
    return common | chosen, common | ((first ^ second) - chosen)


def checkpoints(x, seed, times):
    rng = Random(seed)
    users = x.shape[0]
    lengths = np.diff(x.indptr)
    popularity = x.getnnz(axis=0)
    rows = [set(map(int, x.indices[a:b])) for a, b in zip(x.indptr[:-1], x.indptr[1:])]
    assert np.all(x.data == 1) and np.array_equal(list(map(len, rows)), lengths)
    unchanged = 0
    stops = {t * users for t in times}
    for attempt in range(1, max(stops) + 1):
        i = rng.randrange(users)
        j = rng.randrange(users - 1)
        if j >= i:
            j += 1
        first, second = rows[i], rows[j]
        left, right = first - second, second - first
        if left and right:
            chosen = set(rng.sample(sorted(left | right), len(left)))
            if chosen != left:
                rows[i], rows[j] = allocation(first, second, chosen)
            else:
                unchanged += 1
        else:
            unchanged += 1
        if attempt in stops:
            assert np.array_equal(list(map(len, rows)), lengths)
            indices = np.fromiter((j for row in rows for j in sorted(row)), dtype=np.int32, count=x.nnz)
            y = sparse.csr_matrix((np.ones_like(x.data), indices, x.indptr.copy()), shape=x.shape)
            np.testing.assert_array_equal(y.getnnz(axis=0), popularity)
            yield attempt, unchanged, y


def check_toy():
    rows = ((0, 1), (0, 2), (1, 2, 3))
    states = [
        s
        for s in product(*(tuple(combinations(range(4), len(row))) for row in rows))
        if [sum(j in row for row in s) for j in range(4)] == [2, 2, 2, 1]
    ]

    def pair_counts(s):
        return tuple(sum(a in row and b in row for row in s) for a, b in combinations(range(4), 2))

    assert len(states) == 12 and len({pair_counts(s) for s in states}) == 6
    assert pair_counts(rows) == pair_counts((rows[1], rows[0], rows[2]))
    changed = ((1, 3), (0, 2), (0, 1, 2))
    assert changed in states and pair_counts(changed) != pair_counts(rows)
    # Enumerate the actual one-step kernel, including transitions to the same state.
    chain = {}
    for s in states:
        prob = Counter()
        for i, j in combinations(range(3), 2):
            left, right = set(s[i]), set(s[j])
            draws = list(combinations(sorted(left ^ right), len(left - right)))
            for draw in draws:
                t = list(s)
                t[i], t[j] = (tuple(sorted(row)) for row in allocation(left, right, set(draw)))
                prob[tuple(t)] += Fraction(1, 3 * len(draws))
        chain[s] = prob
    assert all(sum(p.values()) == 1 for p in chain.values())
    assert all(chain[s][t] == chain[t][s] for s in states for t in states)
    assert {p[s] for s, p in chain.items()} == {Fraction(1, 2), Fraction(7, 18)}
    print("Verified the 12-state kernel, six distinct Gram matrices and the row-permutation control.")


if __name__ == "__main__":
    check_toy()
