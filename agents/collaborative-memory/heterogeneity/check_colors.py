"""Independent exact checks in tanh coordinates and on the sign cube."""

from collections import Counter
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import prod
from operator import xor


def rows(n, size, boundary, first=0):
    """Eliminate one labelled vertex at a time, retaining every edge multiplicity."""
    if first == n:
        if not size and not boundary:
            yield ()
        return
    v = 1 << first
    neighbors = [v | (1 << j) for j in range(first + 1, n)]
    for degree in range(int(bool(boundary & v)), size + 1, 2):
        for edges in combinations_with_replacement(neighbors, degree):
            rest = reduce(xor, edges, boundary)
            if rest.bit_count() <= 2 * (size - degree):
                for tail in rows(n, size - degree, rest, first + 1):
                    yield edges + tail


def colorings(graph, colors):
    """For y=tanh(lambda), each edge occurs at most once per factor J_A."""
    choices = [
        [
            tuple(e if i in subset else 0 for i in range(colors))
            for subset in combinations(range(colors), power)
        ]
        for e, power in Counter(graph).items()
    ]
    for assignment in product(*choices):
        yield tuple(reduce(xor, column) for column in zip(*assignment, strict=True))


# Coefficients of explicit relations among ordered moment products.
# Keys list the three boundary sizes in descending order.
RELATIONS = {
    3: {(6, 0, 0): 2, (4, 2, 0): -1, (2, 2, 2): 2},
    4: {
        (8, 0, 0): 6,
        (6, 2, 0): -3,
        (4, 4, 0): 3,
        (6, 2, 2): 2,
        (4, 4, 2): -1,
    },
}


def residual(m, graph, colors):
    target = (1 << (2 * m)) - 1
    assert reduce(xor, graph) == target
    total = 0
    for labels in colorings(graph, colors):
        if any(label & ~target for label in labels):
            continue
        if colors == 2:
            power = labels[0].bit_count() // 2
            total += (-1) ** power * (power if m % 2 else 1)
        else:
            sizes = tuple(sorted(map(int.bit_count, labels), reverse=True))
            total += RELATIONS[m].get(sizes, 0)
    return total


def check_relations(m):
    """Check every coefficient below D2 and D3, including an outside vertex."""
    vertices = 2 * m
    target = (1 << vertices) - 1
    assert RELATIONS[m][vertices, 0, 0]
    assert all(s[0] < vertices or s == (vertices, 0, 0) for s in RELATIONS[m])
    for d in range(m, m + (2 * m + 2) // 3):
        count = 0
        for graph in rows(vertices + 1, d, target):
            count += 1
            if d < m + m // 2:
                assert residual(m, graph, 2) == 0, graph
            assert residual(m, graph, 3) == 0, graph
        assert count
        print(f"m={m} degree={d} labelled rows={count} residuals=0")
    # At the proposed degrees the same relations fail on these forests.
    star = tuple(1 | (1 << j) for j in range(1, vertices))
    forest = (3, 5, 9, 48) if m == 3 else (3, 5, 9, 48, 80, 144)
    assert residual(m, forest, 2) == {3: 4, 4: 16}[m]
    assert residual(m, star, 3) == {3: 96, 4: -24}[m]


def check_multiples():
    """Test an explicit product of two nonforest combinations, including mixed terms."""
    # Coefficients in J_empty^3 coordinates. X and Y both give 1 on q*y_uv^2.
    match, x, y = (3, 12), (3, 3, 3, 12), (3, 3, 5, 10)
    block = [(1, match), (-1, x), (1, y)]
    accumulated = Counter()
    absolute = Counter()
    for (a, left), (b, right) in product(block, repeat=2):
        graph = left + tuple(e << 4 for e in right)
        assert reduce(xor, graph) == 255
        powers = Counter(graph)
        for counts in product(*(range(n + 1) for n in powers.values())):
            multiplier = tuple(
                e for e, n in zip(powers, counts, strict=True) for _ in range(n)
            )
            if reduce(xor, multiplier, 0):
                continue
            rest = tuple((powers - Counter(multiplier)).elements())
            value = sum(labels == (255, 0, 0) for labels in colorings(rest, 3))
            accumulated[multiplier] += a * b * value
            absolute[multiplier] += value
    assert accumulated == {(): 1, (3, 3): 0, (48, 48): 0, (3, 3, 48, 48): 0}
    assert absolute == {(): 1, (3, 3): 2, (48, 48): 2, (3, 3, 48, 48): 4}
    print("Two-block q multiplier residuals at degrees 2, 2, 4 are all zero.")


def assignments(size):
    """All ordered four-block partitions with sizes 1,1,size,6-size."""
    vertices = set(range(8))
    for i, j in product(vertices, repeat=2):
        if i == j:
            continue
        for middle in combinations(vertices - {i, j}, size):
            a, b = 1 << j, sum(1 << v for v in middle)
            c = 255 ^ (1 << i) ^ a ^ b
            yield (0, a ^ b, a ^ c, b ^ c), (a, b, c, a ^ b ^ c)


def sign(mask):
    return (-1) ** mask.bit_count()


def check_trade():
    """Project the actual products onto full parity, without enumerating matchings."""
    edges = [(1 << i) | (1 << j) for i, j in combinations(range(8), 2)]
    # Each edge gets a separate weight in the second test.
    for weighted in (False, True):
        values = [
            sum((i if weighted else 1) * sign(e & x) for i, e in enumerate(edges, 1))
            for x in range(256)
        ]
        averages = []
        for size, expected, count in ((1, 120, 336), (3, -72, 1120)):
            blocks = list(assignments(size))
            assert len(blocks) == count
            total = 0
            for positive, negative in blocks:
                assert all(
                    sum(sign(e & f) for f in positive) == sum(sign(e & f) for f in negative)
                    for e in edges
                )
                pos, neg = [
                    sum(sign(x) * prod(values[x ^ f] for f in flips) for x in range(256))
                    for flips in (positive, negative)
                ]
                assert pos == -neg
                if not weighted:
                    assert pos == 256 * expected
                total += pos
            averages.append(total * 105 // (count * 256 * expected))
            assert averages[-1] * count * 256 * expected == 105 * total
        assert averages[0] == averages[1] > 0
        print(f"weighted={weighted} matching sum from both Walsh projections={averages[0]}")


if __name__ == "__main__":
    for m in (3, 4):
        check_relations(m)
    check_multiples()
    check_trade()
