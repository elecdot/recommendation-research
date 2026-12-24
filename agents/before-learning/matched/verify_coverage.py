"""Exact synthetic checks of the centered score and two one-bit scoring bounds."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb, perm, prod


def parity(indices):
    return (-1) ** sum(a > b for j, a in enumerate(indices) for b in indices[j + 1 :])


def determinant(rows):
    return sum(
        parity(order) * prod(row[j] for row, j in zip(rows, order, strict=True))
        for order in permutations(range(len(rows)))
    )


def centered(m):
    n = m + 1
    paths = list(permutations(range(n), m))
    order_count = perm(n, m)
    symbols = (*range(1, m), 0)
    records = 0
    for x in product(range(m), repeat=n):
        total = 0
        # Work in the basis (Y_j - 1/2).
        observed = {}
        for path in paths:
            first, last = path[0], path[-1]
            h = [x[i] for i in path[:-1]]
            ends = set(range(n)) - set(path[:-1])
            # Uniformly permute after a nonuniform first draw. The last decision
            # depends on the entire prefix of reports. There are two choices.
            base = 1 + sum(h)
            mass = F(first + 1, sum(range(1, n + 1)) * perm(n - 1, m - 2)) * F(
                base + last, sum(base + i for i in ends)
            )
            total += mass
            assert F(1, 2 * n) <= mass * order_count <= 2 * n
            if len(set(h)) < m - 1:
                continue
            full = h + list(set(symbols) - set(h))
            epsilon = parity([symbols.index(i) for i in full])
            inverse = 1 / (mass * order_count)
            key = (tuple(sorted(path)), last)
            observed[key] = (
                observed.get(key, 0) + mass * inverse * parity(path) * epsilon
            )
        assert total == 1
        # An (n-1)-set in n items is specified by the missing item.
        for j in range(n):
            for missing in range(n):
                if missing == j:
                    continue
                face = [v for v in range(n) if v != missing]
                probe = [v for v in face if v != j]
                matrix = [[m * int(x[i] == k) - 1 for k in range(1, m)] for i in probe]
                expected = F(
                    parity([*probe, j]) * determinant(matrix), m ** (m - 1) * comb(n, m)
                )
                assert expected == observed.get((tuple(face), j), 0)
                records += 1
    return records


def triangles(weights):
    # Numerators with denominator 24. Each edge occurs in at most two triangles.
    out = [[0] * 4 for _ in range(4)]
    for w, (u, v) in zip(weights, ((1, 2), (1, 3), (2, 3)), strict=True):
        for i, j in ((0, u), (u, v), (v, 0)):
            out[i][j] += w
            out[j][i] -= w
    assert all(sum(row) == 0 and min(row) >= -2 for row in out)
    return out


def tag_bounds():
    a, b = (1, 2, 3, 4), (1, 3, 2, 4)  # rates divided by 5
    indices = range(4)
    pairs = list(permutations(indices, 2))
    count = nonzero = 0
    for w in product((-1, 0, 1), repeat=6):
        d = [triangles(w[:3]), triangles(w[3:])]
        model = sum(a[i] * (d[1][i][j] - d[0][i][j]) * a[j] * b[j] for i, j in pairs)
        nonzero += model != 0
        for rates in (a, b):
            eta = 0
            averaged = F(0)
            for x in product((0, 1), repeat=4):
                marked = [0] * 4
                unmarked = [0] * 4
                for i, j in pairs:
                    k = 2 * x[i] + x[j]
                    unmarked[k] += d[x[i]][i][j]
                    marked[k] += d[x[i]][i][j] * rates[j]
                assert not any(unmarked)
                eta = max(eta, sum(map(abs, marked)))
                probs = (
                    [F(u * v, 25) for u, v in zip(a, b, strict=True)]
                    if rates == a
                    else [F(u, 5) for u in a]
                )
                prob = prod(
                    p if yes else 1 - p for p, yes in zip(probs, x, strict=True)
                )
                score = sum(marked) if rates == a else marked[1] + marked[3]
                averaged += prob * score
            assert 25 * averaged == (-model if rates == a else model)
            assert abs(model) <= 25 * eta
            count += 1
    return count, nonzero


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for m in range(2, 5):
        print("centered", m, centered(m))
    print("tag tests, pairs with nonzero model gap", *tag_bounds())
