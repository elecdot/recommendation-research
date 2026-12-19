"""Exact finite jet checks for the five- and six-sign evaluations.

The sign labels are even subsets of the k+1 vertices. The first six
vertices form the target S. The last vertex, if present, lies outside S.
Every input is constructed below. No corpus or holdout is accessed.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product


S = (1 << 6) - 1


def graphs(vertices, degree):
    """One representative per graph orbit, including parallel edges."""
    edges = sorted(a | b for a, b in combinations([1 << i for i in range(vertices)], 2))
    seen = set()
    for graph in combinations_with_replacement(edges, degree):
        boundary = 0
        for edge in graph:
            boundary ^= edge
        if boundary != S or graph in seen:
            continue
        yield graph
        for permutation in permutations(range(6)):
            images = [1 << i for i in (*permutation, 6)]
            image = {
                edge: sum(images[i] for i in range(vertices) if edge & (1 << i))
                for edge in set(graph)
            }
            seen.add(tuple(sorted(image[edge] for edge in graph)))


@cache
def orbit(labels):
    """Column under permutations of S, rows in the product interchangeable."""
    proper = [x for x in labels if x and x != S]
    if len(proper) > 3:
        return None
    signatures = []
    for order in permutations(proper):
        masks = [
            sum(1 << j for j, label in enumerate(order) if label & (1 << i))
            for i in range(7)
        ]
        signatures.append((masks[-1], tuple(sorted(masks[:-1]))))
    return len(proper), labels.count(S), min(signatures)


def coefficients(graph):
    """Orbit sums on J_empty^4 times the jet of interest.

    For a fixed edge, distinct copies must use different row factors.
    The result is symmetric under permutations of the four factors.
    """
    ways = []
    for edge, count in Counter(graph).items():
        ways.append([(edge, boxes) for boxes in combinations(range(4), count)])
    row = Counter()
    for assignment in product(*ways):
        labels = [0] * 4
        for edge, boxes in assignment:
            for box in boxes:
                labels[box] ^= edge
        key = orbit(tuple(sorted(labels)))
        if key is not None:
            row[key] += 1
    return row


def rank(matrix):
    basis = {}
    for row in matrix:
        values = [Fraction(x) for x in row]
        for i in range(len(values)):
            value = values[i]
            if not value:
                continue
            if i not in basis:
                basis[i] = [x / value for x in values]
                break
            values = [x - value * y for x, y in zip(values, basis[i], strict=True)]
    return len(basis)


def orders(k):
    # In this range q^r has order 3r. With >=2 full factors, a contributing
    # target-boundary column would require at least nine edges. Hence four
    # factors suffice for the third-order nuisance test.
    assert k in (5, 6)
    rows = []
    target = orbit((0, 0, 0, S))
    results = {}
    for degree in range(3, 6):
        for graph in graphs(k + 1, degree):
            rows.append(coefficients(graph))
        counts = {5: (1, 2, 6), 6: (1, 3, 11)}
        assert len(rows) == counts[k][degree - 3]
        columns = set().union(*[set(row) for row in rows])
        print(f"k={k} degree={degree} graph_orbits={len(rows)}", end="")
        for j in range(1, 4):
            nuisance = sorted(c for c in columns if c != target and c[0] <= j)
            matrix = [[row[c] for c in nuisance] for row in rows]
            before = rank(matrix)
            after = rank(
                [line + [row[target]] for line, row in zip(matrix, rows, strict=True)]
            )
            print(f" j={j} ranks=({before},{after})", end="")
            if after > before:
                results.setdefault(j, degree)
        print()
    assert results == {1: 3, 2: 4, 3: 5}
    return results


def check_weights():
    """Check the actual graph functionals and matrix printed in the note."""
    edge_lists = [
        "01 23 45",
        "01 02 03 45",
        "01 01 01 23 45",
        "01 01 02 13 45",
        "01 02 03 04 05",
        "01 02 03 14 15",
    ]
    rows = []
    for edges in edge_lists:
        masks = [sum(1 << int(i) for i in edge) for edge in edges.split()]
        rows.append(coefficients(masks))
    keys = sorted(set().union(*rows))
    matrix = [[row[key] for row in rows] for key in keys]
    assert matrix == [
        [4, 4, 0, 0, 4, 4],
        [36, 84, 0, 48, 180, 180],
        [0, 0, 12, 12, 0, 0],
        [0, 72, 0, 144, 240, 336],
        [24, 72, 0, 48, 360, 216],
        [0, 0, 24, 24, 0, 48],
    ]
    weights = [
        (1, (1, 0, 0, 0, 0, 0)),
        (4, (7, -3, 0, 0, 0, 0)),
        (48, (125, -80, -35, 35, 3, 0)),
    ]
    for j, (denominator, numerators) in enumerate(weights, 1):
        for (proper, full, _), line in zip(keys, matrix, strict=True):
            if proper <= j or full:
                value = sum(a * b for a, b in zip(line, numerators, strict=True))
                assert value == (4 * denominator if proper == 0 else 0)
    print("weight checks passed for degrees 3, 4, 5")


if __name__ == "__main__":
    check_weights()
    for k in (5, 6):
        print(orders(k))
