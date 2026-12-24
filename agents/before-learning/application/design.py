"""Two queries on a table of pre-existing bilateral decisions.

Only peer counts enter the policy. The returned arrays give unconditional
path masses under a forced first answer, in the order [no, yes].
"""

from functools import lru_cache
from itertools import combinations
from typing import NamedTuple

import numpy as np
from scipy.optimize import linprog


class Features(NamedTuple):
    asked: int
    received: int
    given: int


def counts(row, u, panel=None):
    """No information from either direction of the focal dyad."""
    peers = [
        card for k, card in row.items() if k != u and (panel is None or k in panel)
    ]
    return Features(len(peers), sum(z for x, z in peers), sum(x for x, z in peers))


def problem(event, u, panel=None):
    keys = {j: counts(event[j], u, panel) for j in event[u]}
    # Sort by peer information. Policies treat identical feature rows symmetrically.
    ids = tuple(sorted(event[u], key=keys.get))
    return tuple(keys[i] for i in ids), ids


def rates(features):
    n, received, given = np.array(features).T
    return (received + 1) / (n + 2), (given + 1) / (n + 2)


def sequential(weights):
    """Plackett-Luce sampling of an ordered pair."""
    p = np.asarray(weights, dtype=float) / sum(weights)
    b = np.outer(p / (1 - p), p)
    np.fill_diagonal(b, 0)
    return b


def two_step(b):
    return np.stack([b, b])


@lru_cache(maxsize=128)
def graph(k):
    ii, jj = np.triu_indices(k, k=1)
    boundary = np.zeros((k, len(ii)))
    boundary[ii, np.arange(len(ii))] = 1
    boundary[jj, np.arange(len(ii))] = -1
    return ii, jj, boundary


def exact_match(features, b, cost):
    """Optimize a linear objective using two capacitated circulations.

    Entry cost[i,j] for i<j multiplies c[i,j] = d_yes[i,j]-d_no[i,j].
    Items with identical input counts are interchangeable. Collapse them
    into types and split each type-to-type flow uniformly back to its edges.
    """
    len(features)
    unique = sorted(set(features))
    index = np.array([unique.index(f) for f in features])
    ix = np.array([index.tolist().index(i) for i in range(len(unique))])
    k = len(ix)
    if k < 3:
        return two_step(b)
    l, r, incidence = graph(k)
    size = np.bincount(index, minlength=k)
    mult = size[l] * size[r]
    upper = b[ix[r], ix[l]] * mult
    lower = -b[ix[l], ix[r]] * mult
    scores = cost[ix[l], ix[r]]
    bounds = np.column_stack([lower, upper])

    def solve(sign):
        if np.max(np.abs(scores)) < 1e-14:
            return np.zeros_like(b)
        result = linprog(
            -sign * scores,
            A_eq=incidence[:-1],
            b_eq=np.zeros(k - 1),
            bounds=bounds,
            method="highs-ds",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not result.success:
            raise ArithmeticError(result.message)
        reduced = np.zeros((k, k))
        reduced[l, r] = result.x / mult
        skew = reduced - reduced.T
        return skew[index[:, None], index[None, :]]

    up = solve(1)
    down = -up if np.array_equal(upper, -lower) else solve(-1)
    return np.stack([b + down, b + up])


def triangle(cost):
    """Uniform unordered triple, then the better of the two cyclic rules."""
    n = len(cost)
    if n < 3:
        return two_step(sequential(np.ones(n)))
    skew = np.zeros((n, n))
    for i, j, k in combinations(range(n), 3):
        gain = cost[i, j] + cost[j, k] + cost[k, i]
        orientation = np.sign(gain) if abs(gain) > 1e-12 else 0
        skew[i, j] += orientation
        skew[j, k] += orientation
        skew[k, i] += orientation
    shift = (skew - skew.T) / (n * (n - 1) * (n - 2))
    base = sequential(np.ones(n))
    return np.stack([base - shift, base + shift])


def greedy(scores, first=None):
    """Take the top two or keep a specified first-item distribution."""
    scores = np.asarray(scores)
    if first is None:
        first = np.isclose(scores, scores.max(), atol=1e-12, rtol=0).astype(float)
        first /= first.sum()
    offered = np.broadcast_to(scores[None, :], (len(scores), len(scores))).copy()
    np.fill_diagonal(offered, -np.inf)
    best = np.isclose(offered, offered.max(axis=1)[:, None], atol=1e-12, rtol=0)
    return first[:, None] * best / best.sum(axis=1)[:, None]


def validate(policy, b=None):
    assert policy.shape[0] == 2 and policy.shape[1] == policy.shape[2]
    assert np.min(policy) >= -1e-9
    assert np.max(abs(policy.diagonal(axis1=1, axis2=2))) <= 1e-10
    assert np.max(abs(policy.sum(axis=(1, 2)) - 1)) <= 1e-9
    assert np.max(abs(policy[1].sum(axis=1) - policy[0].sum(axis=1))) <= 1e-9
    if b is not None:
        for change in policy - b:
            assert np.abs(change.sum(axis=1)).max() <= 1e-9
            assert np.abs(change + change.T).max() <= 1e-9


def payoffs(policy, x, z):
    """Exact for binary cards, or predicted assuming independent Bernoulli cards."""
    x, z = np.asarray(x), np.asarray(z)
    mass = policy[0] * (1 - x[:, None]) + policy[1] * x[:, None]
    y = x * z
    first_yes = policy[1] * x[:, None]
    first_mutual = policy[1] * y[:, None]
    hit = first_mutual + (mass - first_mutual) * y[None, :]
    asks = first_yes + mass * x[None, :]
    any_yes = first_yes + policy[0] * (1 - x[:, None]) * x[None, :]
    return np.array([hit.sum(), (mass * y[None, :]).sum(), asks.sum(), any_yes.sum()])


def plans(features):
    a, r = rates(features)
    joint = a * r
    k = np.outer(a, joint) - np.outer(joint, a)
    policies = {}
    for name, w in (("random", np.ones(len(a))), ("interest", a), ("product", joint)):
        b = sequential(w)
        policies[name] = two_step(b)
        policies[name + "_opt"] = exact_match(features, b, k)
        validate(policies[name + "_opt"], b)
    policies["triple"] = triangle(k)
    validate(policies["triple"], policies["random"][0])
    policies["top_interest"] = two_step(greedy(a))
    policies["top_product"] = two_step(greedy(joint))
    policies["top_given"] = two_step(greedy(r))
    policies["keep_first"] = two_step(greedy(joint, a / a.sum()))
    for policy in policies.values():
        validate(policy)
    return policies


def feature_cycle(features, max_length=None, score_matrix=None):
    """Maximum mean directed cycle, via exact integer walks of lengths <= k.

    Ordering is on feature tuples only. Among ties use shortest length, then
    smallest starting type, then lexicographically smallest reversed prefix.
    """
    from math import lcm

    unique = sorted(set(features))
    k = len(unique)
    if k < 3:
        return ()
    # Each edge weight is numerator / scale**3. Python integers avoid overflow.
    if score_matrix is None:
        scale = lcm(*(f.asked + 2 for f in unique))
        x = [(f.received + 1) * (scale // (f.asked + 2)) for f in unique]
        z = [(f.given + 1) * (scale // (f.asked + 2)) for f in unique]
        w = [[x[i] * x[j] * (z[j] - z[i]) for j in range(k)] for i in range(k)]
    else:
        w = score_matrix(unique)
        assert all(w[i][j] == -w[j][i] for i in range(k) for j in range(k))
    optimum, length, cycle = 0, 1, ()
    for s in range(k):
        total = w[s].copy()
        pred = [[s] * k]
        for step in range(2, min(k, max_length or k) + 1):
            candidates = [[total[i] + w[i][j] for i in range(k)] for j in range(k)]
            total = [max(row) for row in candidates]
            pred.append(
                [row.index(v) for row, v in zip(candidates, total, strict=True)]
            )
            value = total[s]
            if value * length > optimum * step or (
                value * length == optimum * step and step < length
            ):
                path = [s]
                for row in reversed(pred):
                    path.append(row[path[-1]])
                assert path[-1] == s
                optimum, length = value, step
                cycle = tuple(unique[i] for i in reversed(path[1:]))
    assert len(cycle) == len(set(cycle))
    return cycle


def oriented_pair(features, cycle):
    """Start on a uniform cycle vertex. Draw an item uniformly within type."""
    n = len(features)
    if not cycle:
        uniform = two_step(sequential(np.ones(n)))
        return uniform, uniform.copy()
    assert len(cycle) >= 3 and len(cycle) == len(set(cycle))
    directed = np.zeros((n, n))
    groups = [[i for i, f in enumerate(features) if f == g] for g in cycle]
    for i, a in enumerate(groups):
        b = groups[(i + 1) % len(groups)]
        directed[np.ix_(a, b)] = 1 / (len(a) * len(b) * len(cycle))
    plus = np.stack([directed.T, directed])
    minus = plus[::-1].copy()
    validate(plus, (plus[0] + plus[1]) / 2)
    validate(minus)
    return plus, minus
