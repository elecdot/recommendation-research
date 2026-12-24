"""Finite onset designs. All functions use zero-based item and response IDs.

A policy table has one row for each possible feedback prefix of length m-1.
In each row it gives the probabilities of ordered lists of m distinct items
if that prefix is fed externally. Prefix consistency is checked separately.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial

import numpy as np
from scipy.optimize import linprog


def sign(sequence):
    count = sum(x > y for i, x in enumerate(sequence) for y in sequence[i + 1 :])
    return (-1) ** count


@dataclass(frozen=True)
class Spaces:
    n: int
    m: int
    faces: tuple
    boundary: np.ndarray
    paths: tuple
    face_idx: np.ndarray
    orientation: np.ndarray
    words: tuple
    polarity: np.ndarray


def polarity(word, m):
    """Orientation relative to colors (1,2,...,m-1,0), or zero on repeats."""
    if len(set(word)) != m - 1:
        return 0
    missing = sum(range(m)) - sum(word)
    return sign((*word, missing)) * (-1) ** (m - 1)


@lru_cache(maxsize=16)
def spaces(n, m):
    assert n >= m >= 2
    faces = tuple(combinations(range(n), m))
    ridges = {f: i for i, f in enumerate(combinations(range(n), m - 1))}
    boundary = np.zeros((len(ridges), len(faces)), dtype=int)
    for k, face in enumerate(faces):
        for i in range(m):
            rid = ridges[face[:i] + face[i + 1 :]]
            boundary[rid, k] = (-1) ** (m - 1 - i)
    paths = tuple(permutations(range(n), m))
    indices = {f: i for i, f in enumerate(faces)}
    face_idx = np.array([indices[tuple(sorted(p))] for p in paths])
    orientation = np.array([sign(p) for p in paths])
    words = tuple(product(range(m), repeat=m - 1))
    pol = np.array([polarity(h, m) for h in words])
    return Spaces(n, m, faces, boundary, paths, face_idx, orientation, words, pol)


def objective(s, x, y):
    """Rows of x,y are response tables, one per person. Equal weights."""
    x, y = np.atleast_2d(x), np.atleast_2d(y)
    assert x.shape == y.shape and x.shape[1] == s.n
    assert (x >= 0).all() and (x < s.m).all()
    a = np.concatenate([x[:, :, None] == np.arange(1, s.m), y[:, :, None]], axis=2)
    return np.linalg.det(a[:, np.array(s.faces), :]).mean(axis=0)


def max_pair(s, value):
    """Optimal unanchored pair. Decompose a signed vector into two parts."""
    n = len(value)
    result = linprog(
        np.r_[-value, value],
        A_ub=np.ones((1, 2 * n)),
        b_ub=[2],
        A_eq=np.c_[s.boundary, -s.boundary],
        b_eq=np.zeros(len(s.boundary)),
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)
    c = result.x[:n] - result.x[n:]
    return -result.fun, c


def dual_value(s, value):
    """Chebyshev approximation by the row space of the boundary."""
    r = s.boundary.T
    result = linprog(
        np.r_[np.zeros(r.shape[1]), 2],
        A_ub=np.c_[np.r_[r, -r], -np.ones(2 * len(value))],
        b_ub=np.r_[value, -value],
        bounds=(None, None),
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.fun


def realize_pair(s, c):
    assert np.max(np.abs(s.boundary @ c)) < 1e-8
    mass = np.abs(c).sum()
    assert mass <= 2 + 1e-8
    atom = c[s.face_idx] * s.orientation / factorial(s.m)
    middle = np.abs(atom) * 0.5 + (1 - mass * 0.5) / len(s.paths)
    change = np.outer(s.polarity, atom) * 0.5
    return middle + change, middle - change


def best_replacement(s, value, base):
    """Return largest improvement and one policy matching a given baseline."""
    assert base.shape == (len(s.words), len(s.paths))
    alt = base.copy()
    gain = 0
    for h, eps in enumerate(s.polarity):
        if not eps:
            continue
        limits = []
        for orient in (1, -1):
            cap = np.full(len(s.faces), np.inf)
            mask = s.orientation == orient
            np.minimum.at(cap, s.face_idx[mask], base[h, mask])
            limits.append(cap)
        result = linprog(
            -eps * value,
            A_eq=s.boundary,
            b_eq=np.zeros(len(s.boundary)),
            bounds=np.stack([-limits[0], limits[1]], axis=1),
            method="highs",
        )
        if not result.success:
            raise RuntimeError(result.message)
        gain -= result.fun
        alt[h] += result.x[s.face_idx] * s.orientation
    return gain, alt


def table_budget(x, y, m):
    """Closed-form best unanchored gap at the first possible position."""
    x, y = np.asarray(x), np.asarray(y)
    if len(np.unique(x)) < m:
        return 0.0
    widths = sorted((np.ptp(y[x == a]) for a in range(m)), reverse=True)
    return max(2 * np.cumsum(widths) / (2 + (m - 1) * np.arange(1, m + 1)))


def prism(s, x, y):
    """Simplex boundaries along a path changing one chosen item per level."""
    x, y = np.asarray(x), np.asarray(y)
    c = np.zeros(len(s.faces))
    if len(np.unique(x)) < s.m:
        return c
    choices = [np.flatnonzero(x == a) for a in range(s.m)]
    low = [g[y[g].argmin()] for g in choices]
    high = [g[y[g].argmax()] for g in choices]
    diff = y[high] - y[low]
    todo = np.argsort(-diff, kind="stable")
    ratio = np.cumsum(diff[todo]) / (2 + (s.m - 1) * np.arange(1, s.m + 1))
    if ratio.max() == 0:
        return c
    k = ratio.argmax() + 1
    mass = 2 / (2 + (s.m - 1) * k)
    index = {f: i for i, f in enumerate(s.faces)}
    state = low.copy()
    for color in todo[:k]:
        assert high[color] != state[color]
        simplex = state[1:] + state[:1] + [high[color]]
        for i in range(s.m + 1):
            f = simplex[:i] + simplex[i + 1 :]
            c[index[tuple(sorted(f))]] -= mass * (-1) ** (s.m - i) * sign(f)
        state[color] = high[color]
    return c
