"""Exact finite checks for graph-degree.md. All inputs are generated."""

from collections import Counter
from fractions import Fraction
from functools import cache, reduce
from itertools import combinations, permutations, product
from math import prod
from operator import or_, xor


def color_polynomial(graph):
    """Distinguish parallel edge occurrences in the three-color derivative."""
    terms = Counter()
    size = reduce(xor, graph)
    assert size == reduce(or_, graph)
    for colors in product(range(3), repeat=len(graph)):
        boundary = [0, 0, 0]
        for e, i in zip(graph, colors, strict=True):
            boundary[i] ^= e
        triple = (boundary[0] & boundary[1] & boundary[2]).bit_count()
        powers = tuple(b.bit_count() - triple for b in boundary) + (triple,)
        terms[powers] += 1
    return terms


def check_blocks():
    def star(leaves):
        return tuple(1 + (1 << i) for i in range(1, leaves + 1))

    blocks = [
        star(1),
        star(3),
        star(5),
        (3, 5, 9, 18, 34),
        star(7),
        (3, 3, 3, 12),
        (3, 3, 5, 10),
    ]
    terms = [color_polynomial(g) for g in blocks]
    for graph, counts in zip(blocks, terms, strict=True):
        assert sum(counts.values()) == 3 ** len(graph)
        assert all(sum(p) == reduce(or_, graph).bit_count() for p in counts)
    # Homogeneous degree at most eight, so x=1 and nine distinct values
    # of each remaining variable determine each polynomial exactly.
    x = 1
    for y, z, w in product(range(9), repeat=3):
        a = x**2 + y**2 + z**2
        b = (x*y)**2 + (y*z)**2 + (z*x)**2
        c, e, v = (x*y*z)**2, w**2, x*y*z*w
        expected = [
            a,
            a**2 + 4*b + 6*v,
            a**3 + 12*a*b + 48*c + 20*a*v,
            a**3 + 12*a*b + 12*c + 28*a*v + 4*b*e,
            a**4 + 24*a*a*b + 16*b*b + 256*a*c + 42*a*a*v + 56*b*v,
            7*a*a + 6*a*e,
            3*a*a + 8*b + 24*v + 2*a*e,
        ]
        for counts, want in zip(terms, expected, strict=True):
            got = sum(n * y**j * z**k * w**l for (_, j, k, l), n in counts.items())
            assert got == want
    # Verify all positive-order multipliers through the four-vertex jets.
    # The two parallel-edge examples have the same repeated edge (bitmask 3).
    for graph, want in zip(blocks[-2:], (6, 2), strict=True):
        extra = Counter()
        for i, j in combinations(range(len(graph)), 2):
            if graph[i] == graph[j]:
                rest = tuple(e for r, e in enumerate(graph) if r not in (i, j))
                extra[graph[i]] += 2 * color_polynomial(rest)[4, 0, 0, 0]
        assert extra == {3: want}
    print("Seven coloring polynomials verified. Extra derivatives for X,Y are 6,2.")


def matchings(blocks):
    """Yield edge masks in the three-bit group of block flips."""
    if not blocks:
        yield ()
        return
    for i in range(1, len(blocks)):
        for rest in matchings(blocks[1:i] + blocks[i+1:]):
            yield (blocks[0] ^ blocks[i], *rest)


def permanent(edges, flips):
    return sum(
        prod((-1) ** (e & f).bit_count() for e, f in zip(order, flips, strict=True))
        for order in permutations(edges)
    )


def check_trade():
    for sizes, expected, total in [
        ((1, 1, 1, 5), {24: 0, -8: 45, 8: 60}, 120),
        ((1, 1, 3, 3), {24: 6, -8: 63, 8: 36}, -72),
    ]:
        blocks = tuple(i for i, n in zip((0, 1, 2, 4), sizes, strict=True) for _ in range(n))
        counts = Counter()
        for edges in matchings(blocks):
            positive = permanent(edges, (0, 3, 5, 6))
            negative = permanent(edges, (1, 2, 4, 7))
            assert positive == -negative
            counts[positive] += 1
        assert counts == Counter(expected)
        assert sum(k*v for k, v in counts.items()) == total
        print(f"Block sizes {sizes} give {sum(counts.values())} matchings, sum {total}.")


def partitions(n, maximum):
    if n == 0:
        yield ()
    for i in range(min(n, maximum), 0, -1):
        for rest in partitions(n-i, i):
            yield (i, *rest)


def graphs(m, extra, outside):
    """Enumerate degree sequences and core multiplicities. Leaves are exchangeable."""
    size = 2*m
    for out in range(extra + 1 if outside else 1):
        for parts in partitions(extra-out, extra):
            degrees = {i: 1+2*a for i, a in enumerate(parts)}
            if out:
                degrees[size] = 2*out
            core = tuple(combinations(degrees, 2))
            graph = []

            def extend(index):
                if index == len(core):
                    if sum(degrees.values()) + len(parts) > size:
                        return
                    full = graph[:]
                    leaves = iter(range(len(parts), size))
                    for i, n in degrees.items():
                        for _ in range(n):
                            full.append((1 << i) + (1 << next(leaves)))
                    for i in leaves:
                        full.append((1 << i) + (1 << next(leaves)))
                    assert len(full) == m+extra
                    yield tuple(sorted(full))
                    return
                i, j = core[index]
                for n in range(min(degrees[i], degrees[j]) + 1):
                    degrees[i] -= n
                    degrees[j] -= n
                    graph.extend([(1 << i) + (1 << j)] * n)
                    yield from extend(index+1)
                    if n:
                        del graph[-n:]
                    degrees[i] += n
                    degrees[j] += n

            yield from extend(0)


@cache
def orbit_counts(graph):
    """Group labeled triple derivatives, retaining only boundaries inside S."""
    target = reduce(xor, graph)
    terms = Counter()

    def extend(i, a, b):
        if i == len(graph):
            if (a | b) & ~target:
                return
            c = target ^ a ^ b
            terms[tuple(sorted((a.bit_count(), b.bit_count(), c.bit_count())))] += 1
            return
        edge = graph[i]
        extend(i+1, a ^ edge, b)
        extend(i+1, a, b ^ edge)
        extend(i+1, a, b)

    extend(0, 0, 0)
    return terms


TARGET = (0, ())


def row(m, graph, factors, multiples):
    # Multiplication by H^3 pads two-factor columns with one empty label.
    counts = orbit_counts(graph)
    key = (0, 0, 2*m)
    entries = {TARGET: counts[key]}
    for labels, n in counts.items():
        if labels[-1] < 2*m and sum(bool(a) for a in labels) <= factors:
            entries[1, labels] = n
    if multiples:
        assert reduce(or_, graph) == (1 << (2*m)) - 1
        assert len(graph)-m <= 4
        # The only nonempty even multigraphs through four edges are a
        # doubled edge, a triangle, a four-cycle or two doubled edges.
        # Degrees plus edge multiplicities distinguish all isomorphism types.
        for n in range(2, len(graph)-m+1):
            for positions in combinations(range(len(graph)), n):
                sub = tuple(graph[i] for i in positions)
                if reduce(xor, sub):
                    continue
                rest = tuple(e for i, e in enumerate(graph) if i not in positions)
                degrees = Counter()
                for edge in sub:
                    vertex = edge & -edge
                    degrees[vertex] += 1
                    degrees[edge-vertex] += 1
                signature = (tuple(sorted(degrees.values())), tuple(sorted(Counter(sub).values())))
                column = (2, signature)
                # Factorials of multiplier multiplicities are common to
                # the entire orbit and can be dropped from the column.
                entries[column] = entries.get(column, 0) + orbit_counts(rest)[key]
    return entries


def insert(basis, entries):
    fresh = {k: Fraction(n) for k, n in entries.items() if n}
    while fresh:
        pivot = max(fresh)
        scale = fresh[pivot]
        if pivot not in basis:
            basis[pivot] = {k: v / scale for k, v in fresh.items()}
            return
        for k, v in basis[pivot].items():
            fresh[k] = fresh.get(k, 0) - scale*v
            if not fresh[k]:
                del fresh[k]


def check_degrees(m):
    degrees = (m+m//2, m+(2*m+2)//3)
    for factors, degree in zip((2, 3), degrees, strict=True):
        # Below the proposed degree, allow an outside vertex and demand
        # pure representation. At the proposed degree, use only graphs
        # on S and require separation even with all positive q multiples.
        lower, upper = {}, {}
        for extra in range(degree-m+1):
            for graph in graphs(m, extra, extra < degree-m):
                assert reduce(xor, graph) == (1 << (2*m)) - 1
                if extra < degree-m:
                    insert(lower, row(m, graph, factors, False))
                if reduce(or_, graph) == (1 << (2*m)) - 1:
                    insert(upper, row(m, graph, factors, True))
                    if TARGET in upper:
                        assert extra == degree-m
                        break
        assert TARGET not in lower
        assert TARGET in upper
    print(f"k={2*m-1},{2*m}  D2={degrees[0]}  D3={degrees[1]}")


if __name__ == "__main__":
    check_blocks()
    check_trade()
    for m in range(3, 7):
        check_degrees(m)
