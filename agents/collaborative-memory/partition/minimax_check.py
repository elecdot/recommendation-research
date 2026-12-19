"""Test minimax.py against complete small games with exact vertex enumeration."""

from fractions import Fraction
from itertools import combinations, permutations, product

import numpy as np

from minimax import Game, Q


def determinants(a):
    """Direct permutation expansion for integer matrices of size at most four."""
    n = a.shape[-1]
    result = np.zeros(len(a), dtype=np.int64)
    for perm in permutations(range(n)):
        sign = (-1) ** sum(i > j for i, j in combinations(perm, 2))
        result += sign * a[:, np.arange(n), perm].prod(axis=1)
    return result


def exact_vertices(files):
    """Enumerate intersections of all file and box constraints using Cramer."""
    m, k = files.shape
    basis = np.eye(k, k + 1, dtype=np.int64)
    a = np.vstack((np.column_stack((files, np.ones(m, dtype=np.int64))), basis, -basis))
    b = np.r_[np.maximum(files, 0).sum(axis=1), np.zeros(k, dtype=np.int64),
              -np.ones(k, dtype=np.int64)]
    index = np.array(list(combinations(range(len(a)), k + 1)))
    d = determinants(a[index])
    index, d = index[d != 0], d[d != 0]
    points = []
    for i in range(k + 1):
        column = a[index]
        column[:, :, i] = b[index]
        points.append(determinants(column) * np.sign(d))
    nums = np.array(points)
    valid = (a @ nums >= b[:, None] * np.abs(d)).all(axis=0)
    return min(Fraction(int(x), abs(int(y))) for x, y in zip(nums[-1, valid], d[valid], strict=True))


def run():
    rng = np.random.default_rng(81034)
    tested = 0
    while tested < 250:
        k, groups = rng.integers(1, 4, size=2)
        width = int(rng.integers(2, 5)) if groups < 3 else 2
        start = rng.integers(-2, 3, size=k)
        opts = rng.integers(-3, 4, size=(groups, width, k))
        files = np.array([start + sum(pick) for pick in product(*opts)])
        if (files.max(axis=0) <= 0).any() or (files.min(axis=0) >= 0).any():
            continue
        game = Game(start, opts)
        hit = np.maximum(files, 0).sum(axis=1)
        pure = np.array(list(product([0, 1], repeat=k)))
        best, ties = game.deterministic()
        worst = (hit - pure @ files.T).max(axis=1)
        component = np.maximum(files[:, None, :], 0) - pure * files[:, None, :]
        per_cell = component.max(axis=0)
        tied = (per_cell == per_cell.min(axis=0)).all(axis=1)
        assert best == worst.min() and ties == worst[tied].min()
        p = rng.integers(0, Q + 1, size=k)
        loss, gaps = game.worst(p)
        assert loss == (hit * Q - files @ p).max()
        assert (files == gaps).all(axis=1).any()
        assert game.randomized(p)[0] == exact_vertices(files)
        tested += 1
    print("Full Cartesian and vertex checks passed:", tested)


if __name__ == "__main__":
    run()
