"""Count all possible top-five set policies for the fixed grocery monthly Grams.

No customer requests, ranking labels or order identifiers are used. solve() sees
only the three ordered Gram matrices and the frozen three-feature ranker.
This script never writes data and prints no SKU, customer or order identifiers.
"""

import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb
from types import SimpleNamespace

import numpy as np

from all_pairs import H, WORK, top, triple_counts
from limits import envelope, postings

# Imported via limits.py from the reviewed basket implementation.
from grocery import GroceryHistory, decode
from orders import Pair, Queries, triple_features
from recover import incidence
from witness import predict

EPS = 1e-7


def input_data():
    source = [r for r in json.loads((WORK/"groceries.json").read_text())
              if r[1] < 9 and "2017-07" <= r[0] < "2017-10"]
    history = GroceryHistory(source)
    rows = [[history.rows[i] for i in block] for block in history.groups]
    beta = json.loads((WORK/"grocery.json").read_text())["models"]["three"]
    assert len(history.lookup) == 26098 and len(source) == 16839
    assert len(beta) == 38 and not any(k.startswith("tw_") for k in beta)
    return rows, len(history.lookup), beta


def gram(rows, width):
    x = incidence(rows, width)
    return (x.T @ x).tocsr()


def scores(g, beta, q, counts):
    features = Pair.head_only(g).features(q)
    features.update(triple_features(g, q, counts, np.zeros_like(counts)))
    result = sum(features[k] * v for k, v in beta.items())
    result[np.arange(len(q))[:, None], q] = -np.inf
    return result


def bounds(low, high):
    selected = top(low)[:, 1:]
    inside = np.take_along_axis(low, selected, axis=1).min(axis=1)
    outside = high.copy()
    outside[np.arange(len(low))[:, None], selected] = -np.inf
    return selected, inside, inside-outside.max(axis=1)


def solve(grams, beta):
    # The catalog is shared, with the 1,000 head items first in lexical order.
    exact, residual, forced_lengths = [], [], []
    for g in grams:
        _, found, _ = decode(g, 5)
        forced_lengths.append(Counter(map(len, found)))
        r = g-gram(found, g.shape[0])
        r.eliminate_zeros()
        assert r.nnz and r.data.min() > 0
        residual.append(r)
        exact.extend(tuple(j for j in row if j < H) for row in found)
    g = sum(a[:H, :H] for a in grams).toarray()
    heads = [r[:H, :H].toarray() for r in residual]
    # A pair absent in every residual has a point triple count for every candidate.
    active = np.logical_or.reduce([r > 0 for r in heads])
    q = np.column_stack(np.nonzero(np.triu(active, 1)))
    assert len(q) == 145
    fixed = incidence(exact, H)
    known = triple_counts(fixed, q, postings(fixed))
    lo, hi = envelope(q, heads, known)
    width = hi-lo
    assert width.min() == 0 and width.max() == 1
    assert np.count_nonzero(width) == 120 and (width > 0).any(axis=1).sum() == 90

    # With integer width at most one, these are all possible per-candidate scores.
    endpoint = np.stack([scores(g, beta, q, t) for t in (lo, hi)])
    low, high = endpoint.min(axis=0), endpoint.max(axis=0)
    chosen, threshold, gaps = bounds(low, high)
    critical = np.flatnonzero(gaps <= EPS)
    assert len(critical) == 2
    candidates = (width > 0) & (high >= threshold[:, None] - EPS)
    assert (candidates[critical].sum(axis=1) == 1).all()
    c, = np.flatnonzero(candidates[critical].all(axis=0))
    order = critical[np.argsort(lo[critical, c])]
    assert list(lo[order, c]) == [0, 1]
    assert np.array_equal(lo[order, c], known[order, c])
    assert np.all(gaps[np.setdiff1d(np.arange(len(q)), order)] > EPS)

    # Condition only on C's count at each of the two ambiguous contexts.
    policies = []
    for bit in (0, 1):
        left, right = low[order].copy(), high[order].copy()
        left[:, c] = right[:, c] = endpoint[bit, order, c]
        selected, _, margin = bounds(left, right)
        assert (margin > EPS).all()
        assert ((selected == c).any(axis=1) == (bit == 0)).all()
        policies.append(selected)
    assert all(len(set(x) & set(y)) == 4 for x, y in zip(*policies, strict=True))

    ab, be = q[order]
    b, = set(ab) & set(be)
    a, = set(ab) - {b}
    e, = set(be) - {b}
    # Only the August residual can contain ABC or BCE.
    for u in (a, e):
        triples = [min(r[u, b], r[u, c], r[b, c]) for r in heads]
        assert triples == [0, 1, 0]
    r = residual[1]
    assert all(r[u, v] == 1 for u, v in combinations((a, b, c, e), 2))
    assert r[e, e] == 3
    assert any(r[e, z] > 0 and all(r[v, z] == 0 for v in (a, b, c))
               for z in r[e].indices)
    # ABC present consumes AB, AC, BC. Without BCE, AE, BE, CE need three
    # distinct E rows, plus one more for the incompatible external neighbor.
    print("contexts, residual pairs, uncertain counts, ambiguous contexts",
          comb(H, 2), len(q), np.count_nonzero(width), len(order))
    print("smallest positive unconditioned gap", gaps[gaps > EPS].min())
    return SimpleNamespace(q=q, g=g, r=r, lo=lo, hi=hi, base=chosen, known=known,
                           residuals=residual, forced_lengths=forced_lengths,
                           order=order, policies=policies, symbols=(a, b, c, e))


def row(*items):
    return tuple(sorted(items))


def alternatives(august, proof):
    """The lower bound may now inspect the original August binary rows."""
    a, b, c, e = proof.symbols
    r = proof.r
    d, = set.intersection(*(set(r[i].indices) for i in (a, b, c, e))) - {a, b, c, e}
    core = {a, b, c, d, e}
    u, v = sorted(set(r[a].indices) - core)
    w, = (set(r[u].indices) & set(r[v].indices)) - core - {u, v}
    old = [row(a, b, c, d, e), row(b, d), row(a), row(c), row(c), row(e)]
    both = [row(a, b, d, e), row(a, c), row(b, c, d), row(c, e)]
    extra = [row(a, u), row(a, v), row(u, v, w), row(w)]
    first = [row(a, b, d), row(a, c), row(a, e), row(b, c, d, e),
             row(c), row(a, u, v), row(u, w), row(v, w)]

    # Rebalance the number of nonempty orders using two disjoint triangles.
    graph = defaultdict(set)
    for line in august:
        if len(line) == 2 and core.isdisjoint(line):
            x, y = line
            graph[x].add(y)
            graph[y].add(x)
    triangles = sorted((x, y, z) for x in graph for y in graph[x]
                       for z in graph[x] & graph[y] if x < y < z)
    assert len(triangles) == 2 and set(triangles[0]).isdisjoint(triangles[1])
    add = []
    for triangle in triangles:
        old.extend(combinations(triangle, 2))
        add.extend([(j,) for j in triangle] + [triangle])

    for bits, left, right in [((0, 0), old, both+add), ((0, 1), old+extra, first+add)]:
        assert len(left) == len(right)
        assert Counter(left) <= Counter(august)
        assert all(x and x == tuple(sorted(set(x))) for x in right)
        altered = list((Counter(august)-Counter(left)+Counter(right)).elements())
        assert len(altered) == len(august)
        yield bits, altered, len(left)


def verify():
    rows, size, beta = input_data()
    serialized = json.dumps(beta, sort_keys=True, separators=(",", ":")).encode()
    print("three coefficient SHA-256", hashlib.sha256(serialized).hexdigest())
    grams = [gram(month, size) for month in rows]
    proof = solve(grams, beta)
    pm = Pair.head_only(proof.g)
    q = Queries(proof.q, None, None, None, None)
    c = proof.symbols[2]
    for bits, august, swaps in [((1, 1), rows[1], 0), *alternatives(rows[1], proof)]:
        assert (gram(august, size) != grams[1]).nnz == 0
        full = rows[0] + august + rows[2]
        head = incidence([tuple(i for i in line if i < H) for line in full], H)
        t = triple_counts(head, proof.q, postings(head))
        assert np.all(proof.lo <= t) and np.all(t <= proof.hi)
        assert tuple(t[proof.order, c] - proof.lo[proof.order, c]) == bits
        actual = np.sort(predict(proof.g, pm, beta, q, t)[:, 1], axis=1)
        decoded = proof.base.copy()
        for i, bit in enumerate(bits):
            decoded[proof.order[i]] = proof.policies[bit][i]
        assert np.array_equal(actual, decoded)
        net = (Counter(rows[1])-Counter(august)).total()
        assert net == {(1, 1): 0, (0, 0): 12, (0, 1): 14}[bits]
        print("August residual bits, rows taken, net replacements", bits, swaps, net)


if __name__ == "__main__":
    verify()
