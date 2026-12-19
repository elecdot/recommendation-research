"""Synthetic diagnostics for large-N-candidate.md, using one NumPy thread."""

from itertools import combinations, product
from math import e, lgamma, log, pi

import numpy as np


def inverse_root(matrix):
    values, vectors = np.linalg.eigh(matrix)
    assert values[0] > 0
    return (vectors / np.sqrt(values)) @ vectors.T


def cube(d):
    return np.array(list(product((-1.0, 1.0), repeat=d)))


def features(d):
    pairs = list(combinations(range(d), 2))
    embedding = np.zeros((d * d, len(pairs)))
    for k, (i, j) in enumerate(pairs):
        embedding[i * d + j, k] = embedding[j * d + i, k] = 1 / np.sqrt(2)
    return pairs, embedding


def anchor_check(rows, embedding):
    """Compute the whole anchor law by summing over both signed row labels."""
    n, d = rows.shape
    basis = rows.T @ rows / n
    signs = cube(d)
    signed = np.vstack((rows, -rows))
    means = (signed[:, None, :] + signed[None, :, :]).reshape(-1, d) / 4
    mass = np.prod((1 + signs[:, None, :] * means[None, :, :]) / 2, axis=2).mean(1)
    assert abs(mass.sum() - 1) < 1e-12
    pairs = list(combinations(range(d), 2))
    stats = np.column_stack([signs, *[signs[:, i] * signs[:, j] for i, j in pairs]])
    mean = mass @ stats
    assert np.max(abs(mean[:d])) < 1e-12
    assert np.max(abs(mean[d:] - np.array([basis[i, j] / 8 for i, j in pairs]))) < 1e-12
    cov = stats.T @ (mass[:, None] * stats) - np.outer(mean, mean)
    reference = np.eye(len(mean))
    w = np.eye(d) + basis
    reference[d:, d:] = embedding.T @ np.kron(w, w) @ embedding
    whitening = inverse_root(reference)
    smallest = np.linalg.eigvalsh(whitening @ cov @ whitening)[0]
    assert smallest >= 1 / 128 - 1e-12
    return smallest, whitening[d:, d:]


def fourth_sign_moment(covariance, degree):
    """Integrate the derivative along the segment from identity to covariance.

    For Gaussian density f, differentiating in one symmetric off-diagonal
    entry gives the mixed spatial derivative. Integrate it against four
    signs. Two integrations by parts set the two coordinates to zero with
    a factor four. The remaining conditional expectation is an arcsine.
    """
    nodes, weights = np.polynomial.legendre.leggauss(degree)
    values = 0.0
    for node, weight in zip(nodes, weights, strict=True):
        q = np.eye(4) + (node + 1) / 2 * (covariance - np.eye(4))
        for i, j in combinations(range(4), 2):
            a = [i, j]
            b = sorted(set(range(4)) - set(a))
            ab = q[np.ix_(a, b)]
            conditional = q[np.ix_(b, b)] - ab.T @ np.linalg.solve(q[np.ix_(a, a)], ab)
            corr = conditional[0, 1] / np.sqrt(conditional[0, 0] * conditional[1, 1])
            derivative = (4 / pi**2) * np.arcsin(corr) / np.sqrt(1 - q[i, j] ** 2)
            values += weight / 2 * covariance[i, j] * derivative
    return values


def raw_pairs(u, pairs):
    """Compute all four-sign entries, retaining the exact overlaps."""
    gaussian = np.sin(pi * u / 2)
    np.fill_diagonal(gaussian, 1)
    assert np.linalg.eigvalsh(gaussian)[0] > 0.5
    recovered = (2 / pi) * np.arcsin(gaussian)
    np.fill_diagonal(recovered, u[0, 0])
    assert np.max(abs(recovered - u)) < 1e-12
    moments = {(): 1.0}
    moments.update({(i, j): recovered[i, j] for i, j in pairs})
    for indices in combinations(range(len(u)), 4):
        restriction = gaussian[np.ix_(indices, indices)]
        low = fourth_sign_moment(restriction, 8)
        high = fourth_sign_moment(restriction, 16)
        assert abs(low - high) < 1e-12
        moments[indices] = high
    return np.array([[moments[tuple(sorted(set(a) ^ set(b)))] for b in pairs] for a in pairs])


def linear_map(u, embedding):
    identity = np.eye(len(u))
    return embedding.T @ (np.kron(identity, u) + np.kron(u, identity)) @ embedding


def expansion(u, pairs, embedding):
    gamma = u[0, 0]
    off = np.array([u[i, j] for i, j in pairs])
    square = embedding.T @ np.kron(u, u) @ embedding + np.outer(off, off)
    linear = (1 - gamma) * linear_map(u, embedding)
    overlaps = np.zeros((len(u), len(pairs)))
    for k, (i, j) in enumerate(pairs):
        overlaps[i, k] = overlaps[j, k] = off[k]
    correction = -2 * overlaps.T @ overlaps + 2 * np.diag(off**2)
    constant = (1 - gamma) ** 2 * np.eye(len(pairs))
    return square, linear + constant, correction


def check_mixture():
    rng = np.random.default_rng(20261219)
    # Verify the integral on two independent two-coordinate blocks.
    known = np.eye(4)
    known[0, 1] = known[1, 0] = 0.31
    known[2, 3] = known[3, 2] = -0.48
    target = (2 / pi) ** 2 * np.arcsin(0.31) * np.arcsin(-0.48)
    assert abs(fourth_sign_moment(known, 16) - target) < 1e-12
    for n, d in [(3, 6), (4, 7), (5, 8)]:
        pairs, embedding = features(d)
        rows = rng.choice([-1.0, 1.0], size=(n, d))
        base = rows.T @ rows / n
        smallest, white = anchor_check(rows, embedding)
        s = 1 / 64
        coeffs = [(2 * s, s), (s, -s * (1 - 2 * s) / (1 - s))]
        alpha = sum(b for _, b in coeffs) / 8
        assert abs(alpha - s**2 / (8 * (1 - s))) < 1e-14
        assert abs(sum((1 - g) * b for g, b in coeffs)) < 1e-14
        pair_targets = []
        constants = []
        whitened_variations = []
        worst_overlap = 0.0
        worst_cubic = 0.0
        for _ in range(3):
            private = rows * rng.choice([-1.0, 1.0], size=(n, d), p=[1 / 3, 2 / 3])
            c = private.T @ private / n
            q = np.column_stack([private[:, i] * private[:, j] for i, j in pairs])
            raw = alpha * (q.T @ q / n)
            varying = raw.copy()
            pair = alpha * c
            for gamma, b in coeffs:
                u = (gamma + b) * base - b * c
                pair += u / 8
                actual = raw_pairs(u, pairs)
                square, common, correction = expansion(u, pairs, embedding)
                remainder = actual - square - common - correction
                max_entry = max(abs(u[i, j]) for i, j in pairs)
                for i, a in enumerate(pairs):
                    for j, z in enumerate(pairs):
                        error = abs(remainder[i, j])
                        if set(a) & set(z):
                            worst_overlap = max(worst_overlap, error)
                        else:
                            worst_cubic = max(worst_cubic, error / max_entry**3)
                raw += actual / 8
                varying += (square + correction + remainder) / 8
            pair_targets.append(pair)
            constants.append(raw - varying)
            whitened_variations.append(white @ varying @ white)
        assert np.max(np.ptp(pair_targets, axis=0)) < 1e-12
        assert np.max(np.ptp(constants, axis=0)) < 1e-12
        assert worst_overlap < 1e-12 and worst_cubic < 100
        largest = max(np.linalg.norm(matrix, ord="nuc") for matrix in whitened_variations)
        print(
            f"n={n}, d={d} | anchor min={smallest:.6f} | overlap={worst_overlap:.2g}"
            f" | disjoint error/max^3={worst_cubic:.4f} | nuclear/n^2={largest / n**2:.6f}"
        )


def check_entropy():
    """For d=2 the three counts determine the entire four-cell histogram."""
    p = np.array([1 / 8, 1 / 4, 1 / 4, 3 / 8])
    values = np.array([[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 1]])
    mean = p @ values
    covariance = values.T @ (p[:, None] * values) - np.outer(mean, mean)
    assert abs(np.linalg.det(covariance) - p.prod()) < 1e-14
    last = float("inf")
    for size in (8, 32, 128, 512, 2048):
        k = np.arange(size + 1)
        log_factorial = np.array([lgamma(i + 1) for i in range(size + 1)])
        log_choose = log_factorial[-1] - log_factorial - log_factorial[::-1]
        entropy = -log_factorial[-1] - size * (p @ np.log(p))
        for probability in p:
            weights = np.exp(log_choose + k * log(probability) + (size - k) * log(1 - probability))
            entropy += weights @ log_factorial / weights.sum()
        gaussian = 1.5 * log(2 * pi * e * size) + 0.5 * np.linalg.slogdet(covariance)[1]
        gap = gaussian - entropy
        assert 0 < gap < last and gap * size < 3
        last = gap
        print(f"d=2, N={size} | Gaussian minus count entropy={gap:.8f} nats")


if __name__ == "__main__":
    check_mixture()
    check_entropy()
