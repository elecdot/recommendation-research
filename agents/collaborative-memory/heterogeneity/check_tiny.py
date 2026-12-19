"""Exact checks of the low-degree identities in tiny.tex on generated inputs."""

from collections import Counter
from functools import cache, reduce
from itertools import combinations, permutations, product
from math import factorial, prod
from operator import or_


VERTICES = tuple(1 << i for i in range(6))
TARGET = sum(VERTICES)


def binary_check(k):
    """Expand 2^k H_A directly in the original indicator coordinates."""
    # In the five-sign model vertex zero is fixed. For six signs the fixed
    # vertex is outside the six-vertex target.
    bits = VERTICES[6 - k :]
    variables = bits + tuple(a | b for a, b in combinations(bits, 2))
    rows = []
    for degree in range(5):
        for powers in combinations(variables, degree):
            covered = reduce(or_, powers, 0)
            rows.append((powers, covered, 1 << (k - covered.bit_count())))

    @cache
    def numerator(label):
        # The feature product fixes the covered signs at +1. An uncovered
        # label bit makes its Walsh average vanish.
        label &= sum(bits)
        return [(m, c) for m, covered, c in rows if label & ~covered == 0]

    def accumulate(labels, multiplier):
        poly = {(): multiplier}
        for label in labels:
            updated = Counter()
            for x, cx in poly.items():
                for y, cy in numerator(label):
                    if len(x) + len(y) > 4:
                        break
                    updated[tuple(sorted(x + y))] += cx * cy
            poly = updated
        residual.update(poly)

    residual = Counter()
    accumulate((TARGET, 0, 0), 9)
    for i, j in combinations(VERTICES, 2):
        accumulate((TARGET ^ i ^ j, i | j, 0), -3)
    terms = [m for m, c in residual.items() if c]
    assert terms and all(len(m) == 4 for m in terms)
    for i, j in combinations(VERTICES, 2):
        for l in VERTICES:
            if l != i and l != j:
                accumulate((TARGET ^ i ^ j, i | l, j | l), 4)
    assert all(c == 0 for c in residual.values())
    print(f"k={k} fourth-degree terms after P2={len(terms)}, after P2+P3=0")


def individual_check():
    """Apply every upper functional to individual tuples, without orbit sums."""
    graphs = (
        "01 23 45",
        "01 02 03 45",
        "01 01 01 23 45",
        "01 01 02 13 45",
        "01 02 03 04 05",
    )
    columns = []
    for graph in graphs:
        edges = graph.split()
        assignments = Counter()
        for boxes in product(range(4), repeat=len(edges)):
            if len(set(zip(edges, boxes, strict=True))) < len(edges):
                continue
            labels = [0] * 4
            for edge, box in zip(edges, boxes, strict=True):
                labels[box] ^= sum(1 << int(i) for i in edge)
            assignments[tuple(labels)] += 1
        # Distinguishing parallel copies counts a given assignment b! times.
        factor = prod(factorial(c) for c in Counter(edges).values())
        column = Counter()
        for permutation in permutations(VERTICES):
            image = [
                sum(v for j, v in enumerate(permutation) if x >> j & 1)
                for x in range(TARGET + 1)
            ]
            for labels, count in assignments.items():
                assert count % factor == 0
                column[tuple(image[x] for x in labels)] += count // factor
        columns.append(column)
    weights = [(1, (1,)), (4, (7, -3)), (48, (125, -80, -35, 35, 3))]
    tuples = {t for t in set().union(*columns) if 0 in t or TARGET in t}
    assert (TARGET, 0, 0, 0) in tuples
    for order, (denominator, vector) in enumerate(weights, 1):
        for labels in tuples:
            proper = sum(x not in (0, TARGET) for x in labels)
            if proper <= order or TARGET in labels:
                value = sum(w * columns[j][labels] for j, w in enumerate(vector))
                assert value == (720 * denominator if not proper else 0)
    print(f"upper coefficients checked for {len(tuples)} ordered tuples")


if __name__ == "__main__":
    binary_check(5)
    binary_check(6)
    individual_check()
