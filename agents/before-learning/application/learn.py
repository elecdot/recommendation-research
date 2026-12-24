"""Fit a skew score with or without removing components invisible to all cycles."""

from itertools import combinations

import numpy as np

from design import problem, rates


def basis(features):
    a, r = rates(features)
    u, v = 2 * a - 1, 2 * r - 1
    rows = np.array([np.ones_like(u), u, v, u * u, u * v, v * v])
    return np.stack([np.outer(g, h) - np.outer(h, g) for g, h in combinations(rows, 2)])


def project(matrix):
    """Double-center a skew matrix (possibly a stack of matrices)."""
    return (
        matrix
        - matrix.mean(axis=-1, keepdims=True)
        - matrix.mean(axis=-2, keepdims=True)
    )


def train(events, projected, ridge=0.001):
    xx, xy = 0, 0
    units = 0
    for event in events:
        for u, row in event.items():
            if len(row) < 2:
                continue
            features, ids = problem(event, u)
            x, z = np.array([row[j] for j in ids], dtype=float).T
            y = x * z
            targets = np.outer(x, y) - np.outer(y, x)
            matrices = basis(features)
            if projected:
                matrices, targets = project(matrices), project(targets)
            left, right = np.triu_indices(len(row), k=1)
            reg = matrices[:, left, right]
            xx += reg @ reg.T / len(left)
            xy += reg @ targets[left, right] / len(left)
            units += 1
    raw = np.linalg.solve(xx / units + ridge * np.eye(len(xy)), xy / units)
    # Use deterministic coefficient rounding before scoring reserved events.
    return np.round(raw, 10)


def scorer(beta):
    def compute(features):
        w = np.einsum("p,pij->ij", beta, basis(features))
        return np.rint(10**8 * w).astype(np.int64).tolist()

    return compute
