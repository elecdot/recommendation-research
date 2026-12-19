"""One-sided bound on opportunity remaining for a fixed policy.

A profile x records all binary outcomes. The context consists of a query q
(chosen uniformly from H possibilities) and the profile's answers on q.
The incumbent policy must be fixed independently of the evaluation panel.
"""

from functools import lru_cache
from itertools import combinations

import numpy as np


@lru_cache(None)
def menu(d, t):
    observed = np.array(list(combinations(range(d), t)), dtype=int)
    remaining = np.array([[i for i in range(d) if i not in s] for s in observed])
    return observed, remaining


def counts(x, policy, t=2):
    """Summaries indexed by [query, answer pattern, local action]."""
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or not np.isin(x, [0, 1]).all():
        raise ValueError("binary profiles required")
    n, d = x.shape
    q, rem = menu(d, t)
    incumbent = np.asarray(policy).reshape(len(q), 1 << t)
    if np.any((incumbent < 0) | (incumbent >= d-t)):
        raise ValueError("incumbent chooses an unavailable action")
    if not np.issubdtype(incumbent.dtype, np.integer):
        raise ValueError("actions must be integer indices")
    plus = np.zeros((len(q), 1 << t, d-t))
    minus = np.zeros_like(plus)
    mass = np.zeros((len(q), 1 << t))
    powers = 1 << np.arange(t-1, -1, -1)
    for j, (items, others) in enumerate(zip(q, rem, strict=True)):
        answer = (x[:, items] @ powers).astype(int)
        for a in range(1 << t):
            subset = x[answer == a][:, others]
            diff = subset - subset[:, [incumbent[j, a]]]
            mass[j, a] = len(subset)
            plus[j, a] = np.sum(diff > 0, axis=0)
            minus[j, a] = np.sum(diff < 0, axis=0)
    return mass/n, plus/n, minus/n


def per_query(log_scores, policy):
    """Maximal log score per query, subject to at least one action changing."""
    size, patterns, _ = log_scores.shape
    reference = np.asarray(policy).reshape(size, patterns)
    other = log_scores.copy()
    np.put_along_axis(other, reference[..., None], -np.inf, axis=2)
    best = other.max(axis=2)
    return np.maximum(best, 0).sum(axis=1) + np.minimum(best.max(axis=1), 0)


def upper_bound(n, plus, minus, policy, alpha, bet):
    """Bound for a fixed positive bet strictly below one.

    For each number L of query groups with a policy change, optimize the
    sum of the L largest changed-policy scores. The unknown population
    maximizer is fixed, so there is no union over the L's.
    """
    if not 0 < bet < 1 or not 0 < alpha < 1 or n <= 0:
        raise ValueError("invalid bet, alpha, or sample size")
    score = -plus * np.log1p(-bet) - minus * np.log1p(bet)
    best = np.sort(per_query(score, policy))[::-1]
    num = np.arange(1, 1+len(best))
    changes = best.cumsum()/num
    u = -np.expm1(np.log(alpha)/n - changes) * (num/len(best)) / bet
    return min(1., max(0., float(u.max())))


def empirical_opportunity(plus, minus):
    return (plus - minus).max(axis=2).sum()/len(plus)


def evaluate(x, policy, alpha=.05, bet=.035, t=2):
    _, plus, minus = counts(x, policy, t)
    return empirical_opportunity(plus, minus), upper_bound(
        len(x), plus, minus, policy, alpha, bet
    )
