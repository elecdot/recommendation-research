"""Independent Complete Journey audit by exhaustive integer decomposition.

Run from the repository root. Read just the two development JSON files. Neither
the original basket code nor the other review scripts are imported. All counts
are exact. The scoring cross-check here uses binary64 and a spectral inverse.
"""

import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
from math import comb
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.sparse import csr_matrix

H = 1000
WORK = Path("artifacts/collaborative-memory/basket")


def inputs():
    raw = (WORK / "groceries.json").read_bytes()
    beta = json.loads((WORK / "grocery.json").read_bytes())["models"]["three"]
    coef = json.dumps(beta, sort_keys=True, separators=(",", ":")).encode()
    assert hashlib.sha256(raw).hexdigest() == (
        "e7b3ef1117aaa28fe7748138b8bab39b59de15d6ad340923085119c4ddb54b02")
    assert hashlib.sha256(coef).hexdigest() == (
        "73ae3299c93a766caeb7047ad77fc6722b629e3c3907688f594a84bf266d56c0")
    by_month = defaultdict(list)
    invoices = set()
    for day, group, uid, order, items in json.loads(raw):
        digest = hashlib.sha256(f"basket-20261219/{uid}".encode()).hexdigest()
        assert group == int(digest[:16], 16) % 20 < 16
        if group < 9 and "2017-07" <= day < "2017-10":
            assert items and items == sorted(set(items)) and order not in invoices
            invoices.add(order)
            by_month[day[:7]].append(items)
    assert len(invoices) == 16839 and sorted(by_month) == ["2017-07", "2017-08", "2017-09"]
    # Use a single lexical order over the entire dictionary, including the tail.
    labels = sorted({v for rows in by_month.values() for row in rows for v in row})
    index = {v: i for i, v in enumerate(labels)}
    assert len(index) == 26098
    return [[tuple(index[v] for v in row) for row in by_month[m]] for m in sorted(by_month)], beta


def table(rows):
    g = defaultdict(Counter)
    for row in rows:
        for i in row:
            g[i].update(row)
    return dict(g)


def peel(gram):
    """Only use degree-one pivots, independently of all higher-degree rules."""
    g = {i: dict(v) for i, v in gram.items()}
    stack = [i for i in g if g[i][i] == 1]
    known = []
    while stack:
        i = stack.pop()
        if not g[i]:
            continue
        assert g[i][i] == 1
        row = tuple(sorted(g[i]))
        known.append(row)
        for v in row:
            for w in row:
                assert g[v][w] > 0
                g[v][w] -= 1
                if not g[v][w]:
                    del g[v][w]
            if g[v].get(v) == 1:
                stack.append(v)
    return known, {i: v for i, v in g.items() if v}


def cliques(g, row=(), candidates=None):
    if len(row) >= 3:
        yield row
    if candidates is None:
        candidates = sorted(g)
    for i in candidates:
        yield from cliques(g, row + (i,), [j for j in candidates if j > i and j in g[i]])


def large_rows(g, choices):
    """Enumerate multiplicities of all rows of size at least three.

    cap[e] is the remaining edge count. need[i] is how much we must still
    reduce the number of two-item rows at i to respect the diagonal there.
    An integer bit mask represents the set of cliques still available.
    """
    cap = {(i, j): w for i in g for j, w in g[i].items() if i < j}
    need = {i: sum(g[i].values()) - 2*g[i][i] for i in g}
    edges = [tuple(combinations(row, 2)) for row in choices]
    incident = dict.fromkeys(g, 0)
    touch = dict.fromkeys(cap, 0)
    for k, row in enumerate(choices):
        for i in row:
            incident[i] |= 1 << k
        for e in edges[k]:
            touch[e] |= 1 << k

    def visit(mask):
        pool = mask
        for i, deficit in need.items():
            if deficit > 0:
                allowed = mask & incident[i]
                if not allowed:
                    return
                if allowed.bit_count() < pool.bit_count():
                    pool = allowed
        if not pool:
            yield ()
            return
        k = pool.bit_length()-1
        row = choices[k]
        # The remaining multiplicity of this row is zero, or at least one.
        yield from visit(mask ^ (1 << k))
        for i in row:
            need[i] -= len(row)-2
        for e in edges[k]:
            cap[e] -= 1
            if not cap[e]:
                mask &= ~touch[e]
        for completion in visit(mask):
            yield (row,) + completion
        for e in edges[k]:
            cap[e] += 1
        for i in row:
            need[i] += len(row)-2

    yield from visit((1 << len(choices))-1)


def complete(g, large):
    """Reconstruct all smaller rows uniquely, then check every matrix entry."""
    pairs = Counter({(i, j): w for i in g for j, w in g[i].items() if i < j})
    singles = Counter({(i,): g[i][i] for i in g})
    for row in large:
        pairs.subtract(combinations(row, 2))
        singles.subtract((i,) for i in row)
    for pair, w in pairs.items():
        assert w >= 0
        for i in pair:
            singles[i,] -= w
    assert all(v >= 0 for v in singles.values())
    answer = Counter(large) + pairs + singles
    assert table(answer.elements()) == g
    return answer


def check_small():
    rows = [r for n in range(1, 5) for r in combinations(range(4), n)]
    groups = defaultdict(set)
    for n in range(6):
        for example in combinations_with_replacement(rows, n):
            g = table(example)
            key = tuple(sorted((i, j, w) for i in g for j, w in g[i].items() if i <= j))
            groups[key].add(tuple(sorted(example)))
    for examples in groups.values():
        known, g = peel(table(next(iter(examples))))
        solutions = [tuple(sorted(known + list(complete(g, s).elements())))
                     for s in large_rows(g, list(cliques(g)))]
        assert len(solutions) == len(set(solutions))
        assert {s for s in solutions if len(s) <= 5} == examples
    print("small histories and Grams", sum(map(len, groups.values())), len(groups))


class Variant(NamedTuple):
    large: tuple
    triples: tuple
    lengths: tuple
    head_fives: int


class Month(NamedTuple):
    known: list
    core: dict
    variants: list
    lower: Counter
    width: Counter


class Switch(NamedTuple):
    triple: tuple
    candidate: int
    count: int
    low_order: tuple
    high_order: tuple


def decompose(g, head):
    known, core = peel(g)
    options = list(cliques(core))
    solutions = [tuple(sorted(s)) for s in large_rows(core, options)]
    other = [tuple(sorted(s)) for s in large_rows(core, options[::-1])]
    assert len(set(solutions)) == len(solutions) and sorted(solutions) == sorted(other)
    variants = []
    for large in solutions:
        rows = complete(core, large)
        projected = [tuple(head[i] for i in r if i in head) for r in large]
        triples = tuple(sorted(t for r in projected for t in combinations(r, 3)))
        sizes = tuple(sorted(Counter(map(len, rows.elements())).items()))
        variants.append(Variant(large, triples, sizes, sum(len(r) == 5 for r in projected)))
    lower = Counter(variants[0].triples)
    upper = lower.copy()
    for z in variants:
        lower &= Counter(z.triples)
        upper |= Counter(z.triples)
    print("forced rows, remaining vertices, cliques, solutions, varying triples",
          len(known), len(core), len(options), len(variants), len(upper-lower))
    return Month(known, core, variants, lower, upper-lower)


def make_ranker(g, coef):
    """Expand the 36 candidate-dependent features, with EASE by eigendecomposition."""
    pop = np.diag(g)
    size = g.sum(axis=1)/pop
    fixed = (coef["pop"]*np.log(pop) + coef["root_pop"]*np.sqrt(pop)
             + coef["basket"]*np.log(size))
    p = g/pop[:, None]
    cos = g/np.sqrt(np.outer(pop, pop))
    sides = dict(log_co=np.log(1+g), p=p, lp=np.log(1+20*p), cos=cos,
                 lcos=np.log(1+25*cos), back=np.log(1+20*p.T),
                 r_pop=np.sqrt(pop[:, None])*p, small=np.log(1+1000*p/(1+size[:, None])))
    eig, vectors = np.linalg.eigh(g)
    for ridge in (3, 30, 300):
        inv = (vectors/(eig+ridge)) @ vectors.T
        w = -inv/np.diag(inv)
        sides[f"ease{ridge}"] = w
        sides[f"log_ease{ridge}"] = np.arcsinh(50*w)
    linear = sum(coef[k]*v for k, v in sides.items())
    weak = [(coef["weak_"+k], v) for k, v in sides.items()]
    assert len(coef) == 38 and len(sides) == 14

    def rank(i, js, t):
        scores = fixed + linear[i] + linear[js]
        scores += coef["product"]*np.log(1+10000*p[i]*p[js]/pop)
        scores += coef["shared"]*np.log(1+np.minimum(p[i], p[js])*g[i, js, None])
        for weight, v in weak:
            scores += weight*np.minimum(v[i], v[js])
        scores += coef["t_log"]*np.log(1+t)
        scores += coef["t_p"]*t/(1+g[i, js, None])
        scores += coef["t_weak"]*t/(1+np.minimum(g[i], g[js]))
        assert np.isfinite(scores).all()
        scores[:, i] = scores[np.arange(len(js)), js] = -np.inf
        order = np.argsort(-scores, axis=1, kind="stable")[:, :6]
        gap = -np.diff(np.take_along_axis(scores, order, axis=1), axis=1)
        return order[:, :5], gap.min()

    return rank


def policies(grams, beta):
    """Only monthly Grams, a fixed dictionary order and fitted weights are visible."""
    degree = Counter()
    for g in grams:
        degree.update({i: g[i][i] for i in g})
    chosen = sorted(sorted(degree, key=lambda i: (-degree[i], i))[:H])
    head = {i: k for k, i in enumerate(chosen)}
    months = [decompose(g, head) for g in grams]
    pooled = np.zeros((H, H))
    for g in grams:
        for i in head:
            for j, count in g.get(i, {}).items():
                if j in head:
                    pooled[head[i], head[j]] += count
    rank = make_ranker(pooled, beta)

    def certain():
        for month in months:
            for row in month.known:
                yield from combinations((head[i] for i in row if i in head), 3)
            yield from month.lower.elements()

    # Store the three orientations of each lower-bound contribution.
    a, b, c = np.fromiter(certain(), dtype=(np.int32, 3)).T
    qs = np.r_[H*a+b, H*a+c, H*b+c]
    counts = csr_matrix((np.ones(len(qs), dtype=np.int32), (qs, np.r_[c, b, a])),
                        shape=(H*H, H))
    width = sum((month.width for month in months), Counter())
    assert all(v == 1 for v in width.values())  # Also proves disjoint monthly support.
    changes = defaultdict(list)
    for triple in width:
        for i, j in combinations(triple, 2):
            k, = set(triple) - {i, j}
            changes[i, j].append(k)

    # Score all contexts and every combination of the varying integer entries.
    total = cases = 0
    gap = np.inf
    switches = []
    for i in range(H-1):
        js = np.arange(i+1, H)
        base = counts[H*i+js].toarray()
        initial, _ = rank(i, js, base)
        total += len(js)
        for n, j in enumerate(js):
            if (i, j) not in changes:
                continue
            ks = changes[i, j]
            bits = list(product((0, 1), repeat=len(ks)))
            t = np.repeat(base[n:n+1], len(bits), axis=0)
            t[:, ks] += bits
            orders, margin = rank(i, np.full(len(bits), j), t)
            gap = min(gap, margin)
            cases += len(bits)
            assert np.array_equal(initial[n], orders[0])
            if np.all(orders == orders[0]):
                continue
            # Every change must depend on exactly one explicit triple.
            match = [p for p in range(len(ks)) if all(
                np.array_equal(order, orders[-1 if x[p] else 0])
                for x, order in zip(bits, orders, strict=True))]
            p, = match
            k = ks[p]
            assert len(set(orders[0]) & set(orders[-1])) >= 4
            switches.append(Switch(tuple(sorted((i, int(j), k))), k, int(base[n, k]),
                                   tuple(orders[0]), tuple(orders[-1])))
    print("contexts, varying contexts, endpoint vectors, minimum variable gap",
          total, len(changes), cases, gap)
    assert total == comb(H, 2) and gap > 1e-8
    sets = [r for r in switches if set(r.low_order) != set(r.high_order)]
    sets.sort(key=lambda r: r.count)
    order = [r for r in switches if set(r.low_order) == set(r.high_order)]
    assert len(sets) == len(order) == 2 and order[0].triple == order[1].triple
    assert sets[0].candidate == sets[1].candidate
    assert len(set(sets[0].triple) & set(sets[1].triple)) == 2
    assert all(r.candidate in r.low_order and r.candidate not in r.high_order for r in sets)
    assert [r.count for r in sets+order] == [0, 1, 1, 1]
    assert all(r.low_order[0] == r.high_order[0] for r in sets)
    assert sum(r.low_order[0] != r.high_order[0] for r in order) == 1
    keys = tuple(r.triple for r in sets+order[:1])
    assert len(set(keys)) == 3
    return months, keys


def audit(rows, months, keys):
    """Only here inspect actual lengths, memberships and minimum edit distances."""
    print("August original number of full orders of size five", sum(len(r) == 5 for r in rows[1]))
    for mode in ("free", "monthly counts", "monthly lengths"):
        world_count = triple_count = 1
        combined = Counter({(0, 0, 0): 1})
        for m, (source, month) in enumerate(zip(rows, months, strict=True)):
            assert Counter(month.known) <= Counter(source)
            actual = Counter(source) - Counter(month.known)
            lengths = tuple(sorted(Counter(map(len, actual.elements())).items()))
            actual_large = tuple(sorted(r for r in actual.elements() if len(r) >= 3))
            triples = set()
            local = Counter()
            edits = {}
            by_size = defaultdict(Counter)
            for z in month.variants:
                if mode != "free" and sum(n for _, n in z.lengths) != actual.total():
                    continue
                if mode == "monthly lengths" and z.lengths != lengths:
                    continue
                bits = tuple(z.triples.count(k)-month.lower[k] for k in keys)
                local[bits] += 1
                triples.add(z.triples)
                if z.large == actual_large:
                    assert complete(month.core, z.large) == actual and bits == (
                        (1, 1, 0) if m == 1 else (0, 0, 0))
                if m == 1:
                    assert z.head_fives == 1+bits[0]
                    by_size[z.lengths][bits[:2]] += 1
                    if dict(z.lengths).get(5, 0) == dict(lengths)[5]:
                        assert bits[:2] == (1, 1)
                if mode != "free":
                    distance = (actual-complete(month.core, z.large)).total()
                    edits[bits] = min(distance, edits.get(bits, distance))
            assert sum(z.large == actual_large for z in month.variants) == 1
            if mode == "monthly counts" and m == 1:
                assert len(by_size) == 2
                print("August states by size histogram", [dict(d) for d in by_size.values()])
            next_combined = Counter()
            for a, b in product(combined, local):
                state = tuple(x+y for x, y in zip(a, b, strict=True))
                next_combined[state] += combined[a]*local[b]
            combined = next_combined
            print(mode, m+7, "decompositions, triple tables, state counts, minimum edits",
                  local.total(), len(triples), dict(local), edits)
            world_count *= local.total()
            triple_count *= len(triples)
        allowed = [(1, 1)] if mode == "monthly lengths" else [(0, 0), (0, 1), (1, 1)]
        assert combined.total() == world_count
        assert set(combined) == {xy+(z,) for xy in allowed for z in (0, 1)}
        print(mode, "histories, triple tables, top-one, sets, ordered", world_count,
              triple_count, len({x[2] for x in combined}), len({x[:2] for x in combined}),
              len(combined))


def main():
    check_small()
    rows, coef = inputs()
    grams = [table(source) for source in rows]
    upper = sum(1 for g in grams for i in g for j in g[i] if i <= j)
    raw = sum(1+len(row) for block in rows for row in block)
    assert len(set().union(*grams)) < 2**16 and sum(map(len, rows)) < 2**16
    print("input bytes, upper triangles and raw", 6*upper, 2*raw)
    months, keys = policies(grams, coef)
    audit(rows, months, keys)


if __name__ == "__main__":
    main()
