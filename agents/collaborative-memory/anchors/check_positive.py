"""Exact checks for positive.tex. Only synthetic finite alphabets are used."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, lcm, perm, prod


def insert(basis, entries):
    """Rational row reduction. Return True exactly for a new pivot."""
    row = {i: Q(x) for i, x in enumerate(entries) if x}
    while row:
        i = min(row)
        scale = row[i]
        if i not in basis:
            basis[i] = {j: x / scale for j, x in row.items()}
            return True
        for j, x in basis[i].items():
            row[j] = row.get(j, 0) - scale * x
            if not row[j]:
                del row[j]
    return False


def relations(matrix):
    """Yield a basis of left-null vectors, using an appended identity."""
    basis = {}
    cols = len(matrix[0])
    for i, row in enumerate(matrix):
        independent = insert(basis, row + [int(j == i) for j in range(len(matrix))])
        assert independent
    for pivot, row in basis.items():
        if pivot >= cols:
            yield [(j - cols, v) for j, v in row.items()]


def degree_gap(points, k):
    """Use the full derivative constraints. No homogeneous reduction."""
    d = len(points[0])
    indices = [b for b in product(range(2 * k + 1), repeat=d) if sum(b) <= 2 * k]
    values = [[prod(x[i] ** b[i] for i in range(d)) for b in indices] for x in points]
    low = [[v for v, b in zip(row, indices) if sum(b) <= k] for row in values]
    affine = list(relations([[1, *x] for x in points]))
    tests = list(relations(low))
    assert tests
    basis = {}
    for a in indices:
        if not any(a) or sum(a) > 2 * k - 2:
            continue
        for rel in affine:
            row = [0] * len(indices)
            for col, b in enumerate(indices):
                c = prod(perm(i, j) for i, j in zip(b, a))
                if c:
                    row[col] = c * sum(
                        v * prod(x ** (i - j) for x, i, j in zip(points[t], b, a))
                        for t, v in rel
                    )
            insert(basis, row)
    before = len(basis)
    for rel in tests:
        residual = [sum(v * values[t][j] for t, v in rel) for j in range(len(indices))]
        assert not insert(basis, residual)
    for row in values:
        insert(basis, row)
    print(
        f"rows {len(points)} dimension {d} degree {2 * k} constraints {before}"
        f" image {len(basis) - before} low {len(points) - len(tests)}"
    )


def forests(fixed):
    """Check every nonzero partial derivative on the actual sign rows."""
    edges = list(combinations(range(6), 2))
    if fixed:
        rows = [(1,) + x for x in product((-1, 1), repeat=5)]
    else:
        rows = list(product((-1, 1), repeat=6))
    columns = [[x[i] * x[j] for x in rows] for i, j in edges]
    terms = defaultdict(list)
    counts = []
    for size, weight in [(3, 10), (4, -3), (5, 9)]:
        count = 0
        for g in combinations(range(len(edges)), size):
            degrees = Counter(i for e in g for i in edges[e])
            if sorted(degrees.values()) != [1] * 5 + [2 * size - 5]:
                continue
            count += 1
            for j in range(size + 1):
                for diff in combinations(g, j):
                    terms[diff].append((weight, set(g) - set(diff)))
        counts.append(count)
    assert counts == [15, 60, 6]
    zero = 0
    for diff, expansion in terms.items():
        y = [
            sum(c * prod(columns[e][i] for e in g) for c, g in expansion)
            for i in range(len(rows))
        ]
        if not diff:
            assert y == [24 * prod(x) for x in rows]
        else:
            # The intercept and the columns are orthogonal with norm sqrt(N).
            energy = sum(y) ** 2 + sum(
                sum(a * b for a, b in zip(y, x)) ** 2 for x in columns
            )
            assert energy == len(rows) * sum(a * a for a in y)
            zero += not any(y)
    print(f"sign rows {len(rows)} forests {counts} partials {len(terms) - 1} zero {zero}")


def multiply(*factors):
    poly = {0: 1}
    for f in factors:
        new = defaultdict(int)
        for i, x in poly.items():
            for j, y in f.items():
                new[i + j] += x * y
        poly = new
    return poly


def support():
    """Search attainable shifts on a sparse alphabet with negative powers."""
    levels = (-4, -1, 1, 7)
    hidden = [
        {levels[i]: x for i, x in row}
        for row in relations([[1, x] for x in levels])
    ]
    cubic = {x: Q(1, prod(x - y for y in levels if y != x)) for x in levels}
    assert [sum(cubic[x] * x**j for x in levels) for j in range(4)] == [0, 0, 0, 1]
    p = multiply(hidden[0], {-4: 1, 7: -1}, {-1: 1, 1: -1})
    for anchor in levels:
        differences = [{x: 1, anchor: -1} for x in levels if x != anchor]
        mixed = [multiply(u, w) for u, w in product(differences, hidden)]
        pure = [multiply(*ds) for ds in combinations_with_replacement(differences, 4)]
        lengths = []
        for target, q, factors, count in [(cubic, 1, mixed, 2), (p, 3, pure, 4)]:
            for length in range(count, 12):
                exponents = range(length * min(levels), length * max(levels) + 1)
                basis = {}
                shifts = {
                    sum(rows) for rows in combinations_with_replacement(levels, length - count)
                }
                for f, s in product(factors, sorted(shifts)):
                    insert(basis, [f.get(x - s, 0) for x in exponents])
                padded = [target.get(x - (length - q) * anchor, 0) for x in exponents]
                if not insert(basis, padded):
                    lengths.append(length)
                    break
        assert lengths == [5, 6]
        print("anchor", anchor, "lengths", lengths)


def derivative(n, radius):
    """Differentiate polynomials through degree n exactly at the center."""
    k = n // 2
    step = radius / k
    weights = {}
    for i in range(1, k + 1):
        w = Q((-1) ** (i + 1) * comb(n, k - i), i * comb(n, k)) / step
        weights[i * step] = w
        weights[-i * step] = -w
    for j in range(n + 1):
        assert sum(w * x**j for x, w in weights.items()) == (j == 1)
    return weights


def table(p, n):
    """Exact n-fold convolution by integer arithmetic."""
    den = lcm(*(x.denominator for x in p))
    row = [int(x * den) for x in p]
    law = [1]
    for _ in range(n):
        new = [0] * (len(law) + len(p) - 1)
        for j, mass in enumerate(law):
            for i, weight in enumerate(row):
                new[i + j] += mass * weight
        law = new
    return [Q(x, den**n) for x in law]


def equal_laws(n):
    """Replace the adjoint bump by finite exact differentiation for this n."""
    p0 = Q(1, 4)
    v = [-1, 3, -3, 1]
    signed = defaultdict(Q)
    hidden = derivative(n, Q(1, 24))
    visible = derivative(n, Q(1, 2 * n))
    for t, wt in hidden.items():
        signed[tuple(p0 + t * x for x in v)] += wt
    for j in range(4):
        a, b = (j + 1) // 2, j // 2
        u = [int(i == a + 1) - int(i == a) for i in range(4)]
        w = [int(i in (b, b + 2)) - 2 * int(i == b + 1) for i in range(4)]
        for t, wt in hidden.items():
            for s, ws in visible.items():
                p = tuple(p0 + t * x + s * y for x, y in zip(w, u))
                signed[p] -= p0 * wt * ws / (n - 1)
    area = sum(max(0, w) for w in signed.values())
    assert area > 0 and sum(signed.values()) == 0
    contrast = Q()
    means = [Q(), Q()]
    diff = [Q()] * (3 * n + 1)
    for p, weight in signed.items():
        assert sum(p) == 1 and min(p) > 0
        mean = sum(i * x for i, x in enumerate(p))
        assert abs(mean - Q(3, 2)) <= Q(1, n)
        means[weight > 0] += abs(weight) * mean / area
        contrast += weight * sum(i**3 * x for i, x in enumerate(p))
        for i, x in enumerate(table(p, n)):
            diff[i] += weight * x
    assert means == [Q(3, 2)] * 2 and contrast == 6 and not any(diff)
    print("scalar n", n, "table cells", len(diff), "gap", contrast / area)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The verification requires Python assertions.")
    degree_gap([(i,) for i in (-3, 0, 1, 4, 7, 10)], 2)
    degree_gap([(2 * i + j - 4, i - 3 * j + 1) for i in range(5) for j in range(5 - i)], 3)
    degree_gap([(i, i * i) for i in range(-5, 6)], 4)
    degree_gap(list(product((-1, 1), repeat=3)), 2)
    for fixed in (True, False):
        forests(fixed)
    support()
    for n in (4, 8, 16):
        equal_laws(n)
