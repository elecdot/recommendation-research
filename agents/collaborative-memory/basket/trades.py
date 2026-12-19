"""Search for exact alternatives to head basket groupings. No customer output."""
from collections import defaultdict
from itertools import combinations

import numpy as np

import retail
from controls import counts_only
from evaluate import shortlist
from orders import H, Queries, Triples, task
from recover import count
from summarize import RUNS, table


def cells(context, items):
    a, b, c = items
    def row(*xs):
        return tuple(sorted(context+xs))
    return [row(), row(a, b), row(a, c), row(b, c)], [row(a), row(b), row(c), row(a, b, c)]


def switches(rows, max_background=3):
    """Return feasible one-triple changes with common background size at most three."""
    source = set(rows)
    seen = set()
    edges = defaultdict(lambda: defaultdict(set))
    for row in sorted(source):
        if 3 <= len(row) <= 3+max_background:
            for abc in combinations(row, 3):
                s = tuple(i for i in row if i not in abc)
                _, old = cells(s, abc)
                if all(x in source for x in old):
                    seen.add((abc, -1, s))
        if 2 <= len(row) <= 2+max_background:
            for a,b in combinations(row, 2):
                s = tuple(i for i in row if i!=a and i!=b)
                if s in source:
                    edges[s][a].add(b)
    for s, links in edges.items():
        for a, neighbors in links.items():
            for b in neighbors:
                for c in neighbors & links.get(b, set()):
                    seen.add(((a, b, c), 1, s))
    for abc, direction, s in sorted(seen):
        left, right = cells(s, abc)
        old, new = (left, right) if direction > 0 else (right, left)
        assert all(x in source for x in old)
        assert len(set(old)) == 4
        sub = list(sorted(s+abc))
        def matrix(r):
            return count([tuple(sub.index(i) for i in x) for x in r], len(sub))
        assert np.array_equal(matrix(old), matrix(new))
        yield abc, direction, s


def trades(rows):
    for abc, direction, _ in switches(rows):
        yield abc, direction


def evaluate(h, queries, groups):
    # Each alternative world is defined *before* seeing requests. Different
    # requests may have different ambiguity witnesses; this is not one attack.
    options = set()
    nrows = 0
    for indices in groups:
        for event in trades([h.head[i] for i in indices]):
            options.add(event)
            nrows += 1
    answer = dict(witnesses=nrows, changes=len(options), contexts=0,
                  ambiguous_one=0, ambiguous_five=0, visits_one=0., visits_five=0.)
    if not options:
        return answer
    touched = []
    for abc, direction in sorted(options):
        for a,b in combinations(abc, 2):
            c, = set(abc) - {a,b}
            touched.append((a, b, c, direction))
    # Changes to the count score can only concern a permutation of a,b,c.
    rows = np.array(touched)
    q = Queries(rows[:, :2], None, None, None, None)
    t, _ = Triples(h.head).scores(q.pair)
    actual = shortlist(counts_only(h.g, q, t))
    t[np.arange(len(t)), rows[:, 2]] += rows[:, 3]
    assert np.all(t>=0)
    other = shortlist(counts_only(h.g, q, t))
    answer["contexts"] = len(set(map(tuple, q.pair)))
    for key, k in [("one",1), ("five",5)]:
        changed = (np.sort(actual[:, :k]) != np.sort(other[:, :k])).any(axis=1)
        pairs = set(map(tuple, q.pair[changed]))
        answer["ambiguous_"+key] = len(pairs)
        answer["visits_"+key] = queries.weight[[tuple(p) in pairs for p in queries.pair]].sum()
    return answer


def main():
    records = retail.load()
    out = []
    for i in RUNS:
        h, q, spec = task(records, i, "dev")
        for key, groups in [("head",h.groups), ("pooled_head",[np.arange(len(h.rows))])]:
            result = evaluate(h, q, groups)
            out.append(dict(month=spec["month"], scheme=key, **result))
    table("trades", out)


if __name__ == "__main__":
    main()
