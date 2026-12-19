"""All possible top-one, top-five set and ordered top-five policies.

Use only Gram matrices and the fixed coefficients for the upper bound. The
optional length side information is restricted to one count in August. Whole
binary rows enter the lower bound, never an evaluation request or identifier.
"""
from collections import Counter
from itertools import combinations, product
from math import comb

import numpy as np

from catalogue import H, Pair, Queries, alternatives, gram, input_data, predict, row, solve
from catalogue_precision import ONE, enclose
from orders import Triples


def orders_at_endpoints(proof, beta):
    """Certify all Cartesian products of candidate count intervals per context."""
    interval = enclose(proof.g, beta)
    fixed = []
    changes = {}
    margins = []
    for j, (a, b) in enumerate(proof.q):
        low, high = proof.lo[j], proof.hi[j]
        uncertain = np.flatnonzero(high != low)
        scores = {i: interval(a, b, i, low[i], low[i]) for i in range(H) if i not in (a, b)}
        endpoints = [(scores[i], interval(a, b, i, high[i], high[i])) for i in uncertain]
        results = {}
        for bits in product((0, 1), repeat=len(uncertain)):
            for i, pair, bit in zip(uncertain, endpoints, bits, strict=True):
                scores[i] = pair[bit]
            assert all(box.lo <= box.hi for box in scores.values())
            ranking = tuple(sorted(scores, key=lambda i: -scores[i].lo)[:5])
            gaps = [scores[x].lo-scores[y].hi for x, y in zip(ranking, ranking[1:])]
            gaps.append(scores[ranking[4]].lo-max(s.hi for i, s in scores.items() if i not in ranking))
            assert min(gaps) > 0
            margins.append(gaps)
            results[bits] = ranking
        fixed.append(results[(0,)*len(uncertain)])
        if len(set(results.values())) == 1:
            continue
        # A single candidate's count must explain all observed variation.
        drivers = []
        for k, c in enumerate(uncertain):
            branches = [{r for bits, r in results.items() if bits[k] == bit} for bit in (0, 1)]
            if all(len(v) == 1 for v in branches):
                drivers.append((c, tuple(next(iter(v)) for v in branches)))
        assert len(drivers) == 1
        changes[j] = drivers[0]
    assert len(margins) == 315 and len(changes) == 4
    minimum = list(map(min, zip(*margins)))
    print("endpoint cases, comparisons", len(margins), 5*len(margins))
    print("minimum gap at ranks 1 to 5 rounded down to 1e-9",
          [m*10**9//ONE for m in minimum])
    return np.asarray(fixed), changes


def verify_drivers(proof, changes):
    c = proof.symbols[2]
    for j in proof.order:
        candidate, (low, high) = changes[j]
        assert candidate == c and low[:4] == high[:4] and low[4] == c and c not in high
    september = []
    positions = []
    for j in set(changes) - set(proof.order):
        k, (low, high) = changes[j]
        a, b = proof.q[j]
        triple = row(a, b, k)
        september.append(triple)
        assert (proof.known[j, k], proof.lo[j, k], proof.hi[j, k]) == (1, 1, 2)
        feasible = [min(r[u, v] for u, v in combinations(triple, 2)) for r in proof.residuals]
        assert feasible == [0, 0, 1]
        i = low.index(k)
        assert high.index(k) == i+1
        assert high == low[:i] + (low[i+1], low[i]) + low[i+2:]
        positions.append(i)
    assert len(set(september)) == 1 and sorted(positions) == [0, 1]
    return september[0]


def five_cliques(r):
    """A five-item row requires five mutually adjacent vertices."""
    graph = {u: set(r[u].indices)-{u} for u in np.flatnonzero(r.diagonal())}
    for u, neighbors in graph.items():
        for others in combinations(sorted(v for v in neighbors if v > u), 4):
            if all(b in graph[a] for a, b in combinations(others, 2)):
                yield (u, *others)


def impossible(r, clique):
    # Two degree-two members would need two distinct remaining rows, each with
    # both outside items, even though the outside pair occurs only once.
    for u, v in combinations(clique, 2):
        if r[u, u] != 2 or r[v, v] != 2 or r[u, v] != 1:
            continue
        common = (set(r[u].indices) & set(r[v].indices))-set(clique)
        if any(r[i, j] == 1 for i, j in combinations(common, 2)):
            return True
    return False


def force_august(proof, august_count):
    r = proof.residuals[1]
    remaining = august_count-proof.forced_lengths[1][5]
    cliques = list(five_cliques(r))
    assert remaining == 2 and len(cliques) == 3
    assert all(min(r[i, j] for i, j in combinations(c, 2)) == 1 for c in cliques)
    possible = [c for c in cliques if not impossible(r, c)]
    assert len(possible) == remaining
    assert sum(set(proof.symbols) <= set(c) for c in possible) == 1
    print("August length-five count, forced, residual, candidate cliques, remaining cliques",
          august_count, proof.forced_lengths[1][5], remaining, len(cliques), len(possible))


def september_witness(rows, triple, r):
    source = Counter(rows)
    for p, t in combinations(triple, 2):
        q, = set(triple)-{p, t}
        for s in sorted((set(r[p].indices) & set(r[t].indices))-set(triple)):
            old = Counter([row(s), row(p, t, s), row(q, t), row(p, q)])
            if old <= source:
                new = Counter([row(p, q, t), row(p, s), row(t, s), row(q)])
                updated = list((source-old+new).elements())
                assert Counter(map(len, updated)) == Counter(map(len, rows))
                assert (source-Counter(updated)).total() == 4
                return updated
    raise AssertionError("No length-preserving September witness")


def witness_counts(rows, size, grams, beta, proof, fixed, changes, triple):
    """Only these constructions require the true grouping of the input orders."""
    september = september_witness(rows[2], triple, proof.residuals[2])
    assert (gram(september, size) != grams[2]).nnz == 0
    policies, same_lengths = [], []
    pm = Pair.head_only(proof.g)
    q = Queries(proof.q, None, None, None, None)
    for (x, y), august, _ in [((1, 1), rows[1], 0), *alternatives(rows[1], proof)]:
        assert len(august) == len(rows[1]) and (gram(august, size) != grams[1]).nnz == 0
        for z, last in enumerate((rows[2], september)):
            head = [tuple(i for i in line if i < H) for line in rows[0]+august+last]
            t, _ = Triples(head).scores(proof.q)
            assert np.all((proof.lo <= t) & (t <= proof.hi))
            decoded = fixed.copy()
            for j, (k, branch) in changes.items():
                bit = {proof.order[0]: x, proof.order[1]: y}.get(j, z)
                assert t[j, k] == proof.lo[j, k]+bit
                decoded[j] = branch[bit]
            actual = predict(proof.g, pm, beta, q, t)[:, 1]
            assert np.array_equal(actual, decoded)
            policies.append(decoded)
            if Counter(map(len, rows[1])) == Counter(map(len, august)):
                same_lengths.append(decoded)

    def counts(outputs):
        return (len({m[:, 0].tobytes() for m in outputs}),
                len({np.sort(m, axis=1).tobytes() for m in outputs}),
                len({m.tobytes() for m in outputs}))

    assert counts(policies) == (2, 3, 6) and counts(same_lengths) == (2, 1, 2)
    print("inputs, policy counts with monthly order totals, counts with monthly lengths",
          comb(H, 2), counts(policies), counts(same_lengths))


def verify():
    rows, size, beta = input_data()
    grams = [gram(month, size) for month in rows]
    proof = solve(grams, beta)
    fixed, changes = orders_at_endpoints(proof, beta)
    triple = verify_drivers(proof, changes)
    force_august(proof, sum(len(r) == 5 for r in rows[1]))
    witness_counts(rows, size, grams, beta, proof, fixed, changes, triple)


if __name__ == "__main__":
    verify()
