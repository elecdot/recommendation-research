"""Independent finite checks for joint-referee.md. All inputs are generated."""

import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path


def partitions(total, maximum):
    if total == 0:
        yield ()
    for a in range(min(total, maximum), 0, -1):
        for rest in partitions(total - a, a):
            yield (a,) + rest


def diagrams(m, outside, extra):
    """Endpoint degree accounting. Leaves are interchangeable.

    Every one of 2m target vertices has positive odd degree. An outside
    vertex, when present, has even degree. Distribute the extra pairs of
    endpoints. Enumerate all multiplicities between non-leaves. Complete
    uniquely up to leaf permutations. Duplicate isomorphic rows are safe.
    """
    size = 2 * m
    for ext in range(extra + 1 if outside else 1):
        for parts in partitions(extra - ext, extra):
            degrees = {i: 1 + 2 * a for i, a in enumerate(parts)}
            if ext:
                degrees[size] = 2 * ext
            core = list(combinations(degrees, 2))
            bounds = [range(min(degrees[i], degrees[j]) + 1) for i, j in core]
            for counts in product(*bounds):
                remaining = degrees.copy()
                graph = []
                for (i, j), count in zip(core, counts, strict=True):
                    remaining[i] -= count
                    remaining[j] -= count
                    graph.extend([(1 << i) + (1 << j)] * count)
                if any(x < 0 for x in remaining.values()):
                    continue
                if sum(remaining.values()) + len(parts) > size:
                    continue
                leaves = iter(range(len(parts), size))
                for i, n in remaining.items():
                    for _ in range(n):
                        graph.append((1 << i) + (1 << next(leaves)))
                for i in leaves:
                    graph.append((1 << i) + (1 << next(leaves)))
                assert len(graph) == m + extra
                yield tuple(sorted(graph))


@cache
def expansion(graph):
    """Coefficients of all ordered products of three graph polynomials."""
    terms = Counter({(0, 0, 0): 1})
    for edge, n in Counter(graph).items():
        fresh = Counter()
        for subset in combinations(range(3), n):
            for labels, count in terms.items():
                changed = list(labels)
                for j in subset:
                    changed[j] ^= edge
                fresh[tuple(changed)] += count
        terms = fresh
    return terms


@cache
def orbit(size, labels):
    """Order the three factors and record each vertex's membership pattern."""
    def signature(order):
        values = [
            sum(((x >> i) & 1) << j for j, x in enumerate(order))
            for i in range(size + 1)
        ]
        return values[-1], tuple(sorted(values[:-1]))

    return sum(bool(x) for x in labels), min(map(signature, permutations(labels)))


def coefficient_row(m, graph):
    """Multiply all jets by J_empty^3 and retain the target boundary only."""
    size = 2 * m
    target = (1 << size) - 1
    coeff = Counter()
    triple = (target, 0, 0)
    for labels, count in expansion(graph).items():
        if target not in labels:
            coeff[orbit(size, tuple(sorted(labels)))] += count
    # Through degree m+3 the only positive-degree multipliers of q with
    # empty boundary are doubled edges and triangles. Count monomials once.
    for d in range(2, len(graph) - m + 1):
        for subgraph in set(combinations(graph, d)):
            boundary = covered = 0
            for edge in subgraph:
                boundary ^= edge
                covered |= edge
            if boundary:
                continue
            rest = list(graph)
            for edge in subgraph:
                rest.remove(edge)
            coeff[(0, d, covered >> size)] += expansion(tuple(rest))[triple]
    return coeff, expansion(graph)[triple]


def rank(rows):
    basis = {}
    for row in rows:
        a = list(map(Fraction, row))
        for col, pivot in sorted(basis.items()):
            if a[col]:
                a = [x - a[col] * y for x, y in zip(a, pivot, strict=True)]
        i = next((j for j, x in enumerate(a) if x), None)
        if i is not None:
            basis[i] = [x / a[i] for x in a]
    return len(basis)


def check_degrees(k):
    m = (k + 1) // 2
    rows = []
    degrees = (3, 4, 5) if k <= 6 else (4, 6, 7)
    for extra in range(3 if k <= 6 else 4):
        for graph in diagrams(m, k % 2 == 0, extra):
            rows.append(coefficient_row(m, graph))
        keys = set().union(*(set(r) for r, _ in rows))
        results = []
        for j, first in enumerate(degrees, 1):
            # z=0 tests separation even if all positive-order multiples
            # of q are included. z=1 gives the span of pure nuisances.
            for z in (0, 1):
                use = sorted(key for key in keys if z <= key[0] <= j)
                matrix = [[r[key] for key in use] for r, _ in rows]
                augmented = [
                    line + [v] for line, (_, v) in zip(matrix, rows, strict=True)
                ]
                ranks = rank(matrix), rank(augmented)
                assert ranks[1] - ranks[0] == int(m + extra >= first)
                results.append(ranks)
        print(f"k={k} D={m + extra} rows={len(rows)} ranks={results}")


def check_indifference():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "assurance"))
    import numpy as np
    import policy

    # Positive probability under pure iid uniform profiles. On this
    # particular archive 128 markets repeat each of the eight vertices.
    counts = 8 * np.tile(policy.PHI, (128, 1))
    plan = policy.plan(counts, 8, 0.0, 4096)
    assert plan.choose(0.04)
    print(f"indifferent population, one possible archive, trigger={plan.threshold:.12f}")


if __name__ == "__main__":
    for k in (5, 6, 7, 8):
        check_degrees(k)
    check_indifference()
