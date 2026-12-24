"""Exact small-table checks for the three pair-query results.

No random samples. Every numerical assertion with floating point in a
separate referee report is independent of the integer calculations here.
"""

from __future__ import annotations

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

import numpy as np


def signs(n: int, balanced: bool = False) -> np.ndarray:
    return np.array(
        [x for x in product((-1, 1), repeat=n) if not balanced or sum(x) == 0],
        dtype=np.int32,
    )


def index_map(items: int, groups: int) -> np.ndarray:
    return np.arange(items) * groups // items


def paired_graphs() -> dict:
    checked = 0
    counts = Counter()
    for l, q in ((3, 3), (4, 3), (5, 4), (6, 4), (5, 5)):
        group = index_map(l, q)
        h = np.bincount(group).astype(np.int32)
        x = signs(2 * l)
        s = signs(q)
        all_edges = list(combinations(range(2 * l), 2))
        # For every cut, whether each edge crosses, with both signs.
        crossing = np.stack([x[:, i] != x[:, j] for i, j in all_edges], 1).astype(
            np.int32
        )
        modes = signs(comb(q, 2))
        collection = []
        for mode in modes:
            y = np.ones((q, q), np.int32)
            y[np.triu_indices(q, 1)] = mode
            y[np.tril_indices(q, -1)] = y.T[np.tril_indices(q, -1)]
            adj = np.zeros((2 * l, 2 * l), np.int32)
            for i, j in combinations(range(l), 2):
                bit = int(y[group[i], group[j]] > 0)
                for b in (0, 1):
                    edge = (2 * i + b, 2 * j + (bit ^ b))
                    adj[edge] = adj[edge[::-1]] = 1
            assert np.all(adj.sum(0) == l - 1)
            collection.append(adj[np.triu_indices(2 * l, 1)])
        cut = crossing @ np.stack(collection).T
        opt = cut.max(axis=0)
        assert np.array_equal(opt, cut[x.sum(axis=1) == 0].max(axis=0))
        baseline = comb(l, 2) + sum(comb(int(t), 2) for t in h)
        weights = np.array(
            [s[:, i] * s[:, j] * h[i] * h[j] for i, j in combinations(range(q), 2)]
        )
        predicted = baseline + (modes @ weights).max(axis=1)
        assert np.array_equal(opt, predicted)
        counts.update(map(int, opt))
        checked += opt.size
    return {"graphs": checked, "max_cut_histogram": dict(sorted(counts.items()))}


def split_tables() -> dict:
    checked = 0
    assignments = 0
    counts = Counter()
    for l, h, q in ((3, 3, 3), (3, 5, 3), (4, 5, 3), (4, 3, 2)):
        rows, cols = index_map(l, q), index_map(h, q)
        x, y = signs(2 * l, True), signs(2 * h, True)
        s = signs(q)
        xx, yy = s * np.bincount(rows), s * np.bincount(cols)
        checker = np.array([[1, -1], [-1, 1]], np.int32)
        for mode in signs(q * q):
            z = mode.reshape(q, q)
            a = (1 + np.kron(z[rows][:, cols], checker)) // 2
            assert np.all(a.sum(0) == l) and np.all(a.sum(1) == h)
            pred = 2 * int((xx @ z @ yy.T).max())
            opt = int((x @ a @ y.T).max())
            assert opt == pred
            # Directly count successes of the two matching half-rectangles.
            best = ((x + 1) // 2) @ a @ ((y + 1) // 2).T
            best += ((1 - x) // 2) @ a @ ((1 - y) // 2).T
            assert 2 * int(best.max()) - int(a.sum()) == opt
            counts[str(Q(opt, 4 * l * h))] += 1
            assignments += len(x) * len(y)
            checked += 1
    return {
        "tables": checked,
        "assignments": assignments,
        "gains": dict(sorted(counts.items())),
    }


def latent_likelihoods(q: int, denominator: int) -> tuple[list[int], int]:
    """Likelihood ratios with binary spins and beta=1/denominator.

    Entry mask j records negative edges. Expand the prior directly.
    An independent even-subgraph expansion is checked at every full table.
    """
    edges = list(combinations(range(q), 2))
    m = len(edges)
    scale = denominator**m
    # Restrict sigma_0=1 by simultaneous reversal.
    truth = []
    for spins in product((-1, 1), repeat=q - 1):
        s = (1, *spins)
        truth.append(sum((s[i] != s[j]) << k for k, (i, j) in enumerate(edges)))
    weights = [
        (denominator - 1) ** i * (denominator + 1) ** (m - i) for i in range(m + 1)
    ]
    values = [
        sum(weights[(mask ^ t).bit_count()] for t in truth) for mask in range(1 << m)
    ]
    coeffs = []
    for f in range(1 << m):
        parity = 0
        for k, (i, j) in enumerate(edges):
            if (f >> k) & 1:
                parity ^= (1 << i) ^ (1 << j)
        coeffs.append(denominator ** (m - f.bit_count()) if not parity else 0)
    # Sum the even-subgraph weights with the product of the observed signs.
    for j in range(m):
        bit = 1 << j
        for i in range(1 << m):
            if not (bit & i):
                u, v = coeffs[i], coeffs[i | bit]
                coeffs[i], coeffs[i | bit] = u + v, u - v
    assert all(x == len(truth) * y for x, y in zip(values, coeffs, strict=True))
    assert sum(coeffs) == (1 << m) * scale
    return coeffs, scale


def adaptive_advantage(q: int = 5, denominator: int = 4) -> dict:
    """Exact best TV at every depth, all possible query and response paths."""
    values, scale = latent_likelihoods(q, denominator)
    m = comb(q, 2)
    # A state has digits 0 (unseen), 1 (positive) and 2 (negative).
    size = 3**m
    powers = [3**i for i in range(m)]
    full = [
        sum((1 + (mask >> i & 1)) * powers[i] for i in range(m))
        for mask in range(1 << m)
    ]
    dist = [0] * size
    next_steps = [[] for _ in range(size)]
    seen = [0] * size
    layers = [[] for _ in range(m + 1)]
    for state in range(size):
        edges = 0
        for i, b in enumerate(powers):
            if state // b % 3:
                edges |= 1 << i
            else:
                next_steps[state].append((state + b, state + 2 * b))
        seen[state] = edges
        layers[edges.bit_count()].append(state)
    for state, v in zip(full, values, strict=True):
        dist[state] = v - scale
    # dist is the signed mass of all completions with denominator 2^m * scale.
    for k in reversed(range(m)):
        for state in layers[k]:
            candidates = {dist[i] + dist[j] for i, j in next_steps[state]}
            assert len(candidates) == 1
            dist[state] = candidates.pop()
    assert dist[0] == 0

    tv_scale = 2 * (1 << m) * scale
    rows = []
    for budget in range(m + 1):
        fixed = Counter()
        best = [0] * size
        for state in layers[budget]:
            best[state] = abs(dist[state])
            fixed[seen[state]] += best[state]
        # At a fixed prefix the two children are disjoint null cylinders.
        for k in reversed(range(budget)):
            for state in layers[k]:
                best[state] = max(best[i] + best[j] for i, j in next_steps[state])
        f, b = Q(max(fixed.values()), tv_scale), Q(best[0], tv_scale)
        assert 0 <= f <= b <= 1
        assert budget > 2 or b == 0
        assert budget != 3 or b == Q(1, 2 * denominator**3)
        rows.append({"entries": budget, "fixed_tv": str(f), "adaptive_tv": str(b)})
    return {"q": q, "beta": str(Q(1, denominator)), "states": size, "results": rows}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "graph": paired_graphs(),
                "personalization": split_tables(),
                "binary_experiment": adaptive_advantage(),
            },
            indent=2,
        )
    )
