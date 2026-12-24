"""Integer flow for the two-query study. No survey access and no LP solver."""

import itertools
from math import gcd, lcm

import numpy as np


def scores(groups):
    """Common-denominator numerators of accept, return and product scores."""
    scale = lcm(*(f.asked + 2 for f in groups))
    a = [(f.received + 1) * (scale // (f.asked + 2)) for f in groups]
    z = [(f.given + 1) * (scale // (f.asked + 2)) for f in groups]
    product = [p * q for p, q in zip(a, z, strict=True)]
    benefit = [
        [x * v - u * y for u, v in zip(a, product, strict=True)]
        for x, y in zip(a, product, strict=True)
    ]
    return a, product, benefit


def probabilities(weights, sizes):
    """Integer numerators for each ordered pair of distinct individuals."""
    scale = sum(w * k for w, k in zip(weights, sizes, strict=True))
    factor = lcm(*(scale - w for w in weights))
    total = scale * factor
    numer = [[v * w * (factor // (scale - w)) for v in weights] for w in weights]
    common = gcd(total, *(gcd(*row) for row in numer))
    return [[p // common for p in row] for row in numer], total // common


def shortest(arcs, lengths, source):
    """Return shortest path labels, checking absence of negative circuits."""
    n = len(arcs)
    if source is None:
        dist = [0] * n
    else:
        dist = [None] * n
        dist[source] = 0
    for _ in range(n):
        changed = False
        for i, choices in enumerate(arcs):
            if dist[i] is None:
                continue
            for j in choices:
                new = dist[i] + lengths[i][j]
                if dist[j] is None or new < dist[j]:
                    dist[j] = new
                    changed = True
        if not changed:
            return dist
    raise ArithmeticError("Negative residual circuit")


def path(arcs, costs, start, needs):
    """Route on tight arcs, using a shortest route with fewest hops."""
    dist = shortest(arcs, costs, start)
    end = min(
        (j for j, v in enumerate(needs) if v > 0 and dist[j] is not None),
        key=lambda j: (dist[j], j),
    )
    parents = {start: None}
    queue = [start]
    for i in queue:
        for j in arcs[i]:
            if j not in parents and dist[i] + costs[i][j] == dist[j]:
                parents[j] = i
                queue.append(j)
        if end in parents:
            break
    route = [end]
    while route[-1] != start:
        route.append(parents[route[-1]])
    return list(reversed(route))


def circulation(base, weights):
    """Maximize half the inner product on skew changes of a fixed baseline.

    Start at an independent maximizer per edge. Repair its row sums by
    shortest residual paths. An exact reduced-cost check certifies optimality.
    """
    k = len(weights)
    assert all(weights[i][j] == -weights[j][i] for i in range(k) for j in range(k))
    change = [
        [
            base[j][i] if w > 0 else -base[i][j] if w < 0 else 0
            for j, w in enumerate(row)
        ]
        for i, row in enumerate(weights)
    ]
    needs = list(map(sum, change))
    costs = [[-w for w in row] for row in weights]
    while True:
        arcs = [
            [j for j in range(k) if i != j and change[i][j] < base[j][i]]
            for i in range(k)
        ]
        if not any(needs):
            break
        start = next(i for i, r in enumerate(needs) if r < 0)
        route = path(arcs, costs, start, needs)
        found = route[-1]
        amount = min(
            -needs[start],
            needs[found],
            *(base[j][i] - change[i][j] for i, j in itertools.pairwise(route)),
        )
        assert amount > 0
        for i, j in itertools.pairwise(route):
            change[i][j] += amount
            change[j][i] -= amount
        needs[start] += amount
        needs[found] -= amount
    # Optimality requires each residual arc to have nonnegative reduced cost.
    potential = shortest(arcs, costs, None)
    assert all(
        costs[i][j] + potential[i] - potential[j] >= 0
        for i, row in enumerate(arcs)
        for j in row
    )
    for i, row in enumerate(change):
        assert sum(row) == 0
        assert all(
            -base[i][j] <= v <= base[j][i] and v == -change[j][i]
            for j, v in enumerate(row)
        )
    return change


def policies(features, baseline, score_matrix=None):
    """Lift a deterministic type-level optimum uniformly within each type."""
    types = sorted(set(features))
    k = len(types)
    ids = [types.index(f) for f in features]
    sizes = [ids.count(i) for i in range(k)]
    accept, joint, benefit = scores(types)
    if score_matrix is not None:
        benefit = score_matrix(types)
    w = {
        "uniform": [1] * k,
        "interest": accept,
        "product": joint,
        "strong": [v * v for v in joint],
    }[baseline]
    numer, den = probabilities(w, sizes)
    # The diagonal of numer is only for distinct items in the same type.
    pairs = [[sizes[i] * (sizes[j] - int(i == j)) for j in range(k)] for i in range(k)]
    amounts = [
        [pairs[i][j] * v for j, v in enumerate(row)] for i, row in enumerate(numer)
    ]
    assert sum(map(sum, amounts)) == den
    cost_minus = [[-v for v in row] for row in benefit]
    solutions = []
    base = np.array([[numer[i][j] / den for j in ids] for i in ids])
    np.fill_diagonal(base, 0)
    for cost in (cost_minus, benefit):
        change = circulation(amounts, cost)
        # Nonnegative rational path probabilities. Convert only for scoring.
        block = np.array(
            [
                [
                    (amounts[i][j] + v) / (pairs[i][j] * den) if pairs[i][j] else 0
                    for j, v in enumerate(row)
                ]
                for i, row in enumerate(change)
            ]
        )
        policy = block[np.ix_(ids, ids)]
        np.fill_diagonal(policy, 0)
        solutions.append(policy)
    return np.stack([base, base]), np.stack(solutions)
