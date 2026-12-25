"""Exploratory purchase of individual all-positive conjunction counts.

The policy uses only the supplied t-way histograms and previous answers.
The separate in-memory oracle can access the original responses. No item
sets, intersection counts, assignments or participant rows are output.
"""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import comb

import numpy as np
from survey import MINIMA
from survey_projection import balanced_score, certified_dual, menu_a, row_patterns

if not __debug__:
    raise RuntimeError("Exact certificates require Python assertions")


def oracle(table, asked):
    """One paid call for the exact intersection count indexed by a given set."""

    def count(items):
        key = tuple(sorted(items))
        asked.add(key)
        return int(table[:, key].all(axis=1).sum())

    return count


def interpolate(total, target, known):
    """Recover an integer histogram from its binomial moments and specified cells."""
    cols = [z for z in range(total + 1) if z not in known]
    assert len(target) == len(cols)
    # The functions 1, x, binom(x, 2), ... up to len(cols)-1 form a
    # basis for interpolation at the distinct remaining values z.
    masses = dict(known)
    for z in cols:

        def basis(k, center=z):
            value = Q(1)
            for h in cols:
                if h != center:
                    value *= Q(k - h, center - h)
            return value

        s = Q(0)
        for j, moment in enumerate(target):
            coef = sum((-1) ** (j - i) * comb(j, i) * basis(i) for i in range(j + 1))
            s += coef * (moment - sum(comb(i, j) * v for i, v in known.items()))
        assert s.denominator == 1 and s >= 0
        masses[z] = int(s)
    for j, moment in enumerate(target):
        assert moment == sum(comb(z, j) * v for z, v in masses.items())
    return min(sum(abs(z - c) * v for z, v in masses.items()) for c in range(total + 1))


def solve(k, t, counts, ask):
    """All choices here are determined by t-way counts and the requested responses."""
    m = 10
    n = counts[()]
    r = min(k, m - k)
    assert (r, t) in ((4, 3), (5, 3), (5, 4))

    def positives(items):
        key = tuple(items)
        return counts[key] if len(key) <= t else ask(key)

    def small(items):
        if k <= 5:
            return positives(items)
        # Convert to the frequency of all rejections by inclusion-exclusion.
        return sum(
            (-1) ** j * positives(sub)
            for j in range(len(items) + 1)
            for sub in combinations(items, j)
        )

    pats = row_patterns(m, r)
    halves = row_patterns(m, 5)[:126]
    matrix = (row_patterns(m, t) @ pats.T == t).astype(np.int64)
    moments = np.array([small(s) for s in combinations(range(m), t)], dtype=np.int64)
    options = []
    for j, half in enumerate(halves):
        inside = tuple(map(int, np.flatnonzero(half)))
        outside = tuple(map(int, np.flatnonzero(1 - half)))
        target = [sum(small(s) for s in combinations(inside, l)) for l in range(t + 1)]
        loss = abs((pats @ half)[None, :] - np.arange(r + 1)[:, None])
        cap = certified_dual(matrix, moments, loss, n, target[1])
        options.append((cap, j, inside, outside, target))
    best = -1
    choices = []
    tested = 0
    for cap, j, inside, outside, target in sorted(options, key=lambda x: -x[0]):
        if cap < best:
            break
        exact = {r: sum(small(s) for s in combinations(inside, r))}
        if r == 5 and t == 3:
            exact[0] = small(outside)
        score = interpolate(r, target, exact)
        assert score <= cap
        tested += 1
        if score > best:
            best = score
            choices = []
        if score == best:
            choices.append(j)
    return best, sorted(choices), tested


def run(data, k, t):
    a = np.zeros_like(data)
    np.put_along_axis(a, data[:, :k], 1, axis=1)
    start = oracle(a, set())
    given = {s: start(s) for j in range(t + 1) for s in combinations(range(10), j)}
    queries = set()
    best, choices, tested = solve(k, t, given, oracle(a, queries))
    scores = balanced_score(a, row_patterns(10, 5)[:126])
    assert best == scores.max() and choices == np.flatnonzero(scores == best).tolist()
    assert all(len(s) == min(k, 10 - k) for s in queries)
    return {
        "k": k,
        "starting_order": t,
        "added_order": min(k, 10 - k),
        "additional_counts": len(queries),
        "halves_evaluated": tested,
        "certified_optimum_bp": best,
        "optimal_item_splits_up_to_reversal": len(choices),
    }


if __name__ == "__main__":
    data = menu_a()
    print(json.dumps([run(data, k, t) for k, t in MINIMA], indent=2))
