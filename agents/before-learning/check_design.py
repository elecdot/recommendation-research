"""Exhaust the fixed-response design for two through four response levels."""

from collections import Counter
from itertools import permutations, product
from math import factorial

import numpy as np
from channel import compare


def sign(order):
    inversions = sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])
    return -1 if inversions % 2 else 1


def check(levels):
    n = levels + 1
    labels = range(levels)
    identities = range(n)
    orders = list(permutations(identities))
    base = [(order, sign(order)) for order in orders]
    size = factorial(n) // 2
    tables = 0
    for x in product(labels, repeat=n):
        paths = Counter()
        # For a fixed unordered table, compare the two distributions by
        # counting every possible complete order with its arm sign.
        counts = [[0] * n for _ in identities]
        for order, parity in base:
            path = tuple(x[i] for i in order)
            prefix = path[:-2]
            missing = set(labels).difference(prefix)
            desired = -sign((*prefix, *missing)) if len(missing) == 1 else 1
            arm = parity * desired
            paths[path] += arm
            for t, i in enumerate(order):
                counts[t][i] += arm
            if levels == 2:
                step = 1 if path[0] else -1
                assert order[1] == (order[0] + arm * step) % n
        assert not any(paths.values())
        assert not any(any(row) for row in counts[:-2])
        for i in identities:
            others = [x[j] for j in identities if j != i]
            bound = 2 * size // n if len(set(others)) == levels else 0
            assert abs(counts[-2][i]) == bound
            assert counts[-1][i] == -counts[-2][i]
        tables += 1
    print(f"levels={levels} tables={tables} permutations_per_table={len(orders)}")


def check_binary():
    # Independently enumerate the first group, the first bit, and the
    # conditional second group, including nondeterministic responses.
    grid = np.array(list(product((0, 0.5, 1), repeat=3)))
    for x in grid:
        for y in grid:
            a, b, delta = compare(x[None, :], y[None, :])
            values = []
            for arm in (1, -1):
                score = 0
                for i, p in enumerate(x):
                    for step, prob in ((1, p), (-1, 1 - p)):
                        score += prob * y[(i + step * arm) % 3] / 3
                values.append(score)
            assert abs(a - values[0]) + abs(b - values[1]) < 1e-14
            if np.array_equal(x, y):
                assert abs(delta) < 1e-14
    print(f"binary_rate_pairs={len(grid) ** 2}")


if __name__ == "__main__":
    for k in (2, 3, 4):
        check(k)
    check_binary()
