"""Exact finite checks for the polynomial lattice argument. No data files."""

from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, isqrt, prod


def binomial(x, k):
    return comb(x, k) if x >= 0 else (-1) ** k * comb(k - x - 1, k)


def lattice(d, m):
    indices = [
        tuple(axes.count(j) for j in range(d))
        for order in range(1, m + 1)
        for axes in combinations_with_replacement(range(d), order)
    ]

    @cache
    def evaluate(x):
        return tuple(
            prod(binomial(n, k) for n, k in zip(x, a)) for a in indices
        )

    for i, a in enumerate(indices):
        assert evaluate(a)[i] == 1 and not any(evaluate(a)[i + 1 :])

    def difference(steps):
        total = [0] * len(indices)
        for mask in product((0, 1), repeat=len(steps)):
            x = [2 * j - 5 for j in range(d)]
            for use, (axis, h) in zip(mask, steps):
                x[axis] += use * h
            sign = (-1) ** (len(steps) - sum(mask))
            for j, value in enumerate(evaluate(tuple(x))):
                total[j] += sign * value
        return total

    count = 0
    for i, a in enumerate(indices):
        if sum(a) != m:
            continue
        axes = [j for j, n in enumerate(a) for _ in range(n)]
        for steps in product((2, 3), repeat=m):
            delta = difference(list(zip(axes, steps)))
            assert delta[i] == prod(steps) and sum(map(abs, delta)) == delta[i]
            count += 1
        for j in set(axes):
            steps = [(k, 1) for k in axes]
            steps[axes.index(j)] = (j, 7)
            delta = difference(steps)
            assert delta[i] == 7 and sum(map(abs, delta)) == 7
            count += 1
    return len(indices), count


def cube():
    cells = list(product((0, 1), repeat=3))
    pairs = [(1, 2), (0, 2), (0, 1)]
    columns = [(i,) for i in range(3)] + pairs
    features = [[prod(x[j] for j in a) for a in columns] for x in cells]
    checks = 0
    for n, sign in product(range(10000, 10004), (-1, 1)):
        side = isqrt(n)
        # At interaction sign/3 and zero feature drift, p(111)=(3-sign)/24.
        center = n * (3 - sign)
        bounds = ((center + 23) // 24 - side, center // 24 + side)
        origin = (n // 2,) * 3 + (n // 4,) * 3
        for offset in product((0, side - 1), repeat=6):
            y = [a + b for a, b in zip(origin, offset)]
            for h in bounds:
                counts = [n - sum(y[:3]) + sum(y[3:]) - h]
                one = [
                    y[i] - sum(y[3 + j] for j, p in enumerate(pairs) if i in p) + h
                    for i in range(3)
                ]
                counts += [one[2], one[1], y[3] - h, one[0], y[4] - h, y[5] - h, h]
                assert min(counts) > 0 and sum(counts) == n
                assert [
                    sum(c * f for c, f in zip(counts, column))
                    for column in zip(*features)
                ] == y
                checks += 1
    return checks


if __name__ == "__main__":
    for d, m in [(1, 6), (2, 5), (3, 4), (6, 3)]:
        size, checks = lattice(d, m)
        print(f"d={d} m={m} rank={size} mixed-difference identities={checks}")
    for m, q in product(range(1, 7), range(1, 13)):
        period = factorial(m) * q
        for x, j in product(range(-11, 12), range(1, m + 1)):
            assert (binomial(x + period, j) - binomial(x, j)) % q == 0
    print(f"cube and hidden count corners={cube()}")
