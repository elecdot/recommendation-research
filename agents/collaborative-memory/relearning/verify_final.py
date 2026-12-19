"""Finite diagnostics for final-large-review.md. No external input or random draws."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial

import numpy as np


def features(x):
    left, right = np.triu_indices(x.shape[1], 1)
    return np.column_stack((x, x[:, left] * x[:, right]))


def counts_by_table():
    """Exact signed likelihoods after grouping all local row multisets."""
    x = np.array(list(product((-1, 1), repeat=6)), dtype=np.int64)
    parity = x[:, 1:].prod(axis=1)
    # Integer feature counts use 21 digits in base five, each at most four.
    code = features((1 + x) // 2) @ (5 ** np.arange(21, dtype=np.int64))
    assert 5**21 < 2**63
    for size in range(1, 5):
        idx = np.array(list(combinations_with_replacement(range(64), size)), dtype=np.int16)
        mult = np.full(len(idx), factorial(size), dtype=np.int64)
        for i in range(1, size):
            mult //= 1 + (idx[:, i, None] == idx[:, :i]).sum(axis=1)
        plus = mult * (2 + parity[idx]).prod(axis=1)
        minus = mult * (2 - parity[idx]).prod(axis=1)
        assert plus.sum() == minus.sum() == 128**size
        key = code[idx].sum(axis=1)
        order = key.argsort()
        start = np.r_[0, 1 + np.flatnonzero(np.diff(key[order]))]
        delta = plus - minus
        by_table = np.add.reduceat(delta[order], start)
        full = Fraction(int(abs(delta).sum()), 2 * 128**size)
        table = Fraction(int(abs(by_table).sum()), 2 * 128**size)
        assert table == full if size < 4 else table < full
        print(f"active={size} multisets={len(idx)} tables={len(start)} TV={table} full={full}")


def two_blocks():
    """Check the flags, cross terms and posterior calculation using both groups."""
    # p0=1/8, p1=1/16, one filler. All row probabilities have denominator 2048.
    signs = np.array(list(product((-1, 1), repeat=6)), dtype=np.int64)
    theta = np.array(list(product((-1, 1), repeat=2)), dtype=np.int64)
    x = np.ones((132, 15), dtype=np.int64)
    weights = np.empty((132, 4), dtype=np.int64)
    for g in range(2):
        sl = slice(64 * g, 64 * (g + 1))
        x[sl, 7 * g : 7 * (g + 1)] = np.column_stack(
            (signs[:, 0], -signs[:, 0], signs[:, 1:])
        )
        weights[sl] = (2 - g) * (2 + signs[:, 1:].prod(axis=1)[:, None] * theta[:, g])
    x[128, 7:14] = -1
    x[129, -1] = -1
    x[130] = -1
    weights[128:] = np.array([64, 128, 640, 832])[:, None]
    assert np.all(weights.sum(axis=0) == 2048)
    f = features(x)
    assert np.all(weights.T @ x == 512)
    moments = [f.T @ (p[:, None] * f) for p in weights.T]
    assert all(np.array_equal(m, moments[0]) for m in moments)
    # Every possible unordered pair. Equal full tables must give equal posteriors.
    a, b = np.triu_indices(len(x))
    likelihood = weights[a] * weights[b]
    table = f[a] + f[b]
    _, group = np.unique(table, axis=0, return_inverse=True)
    total = np.zeros((group.max() + 1, 4), dtype=np.int64)
    np.add.at(total, group, likelihood * (1 + (a != b).astype(np.int64))[:, None])
    assert np.all(total.sum(axis=0) == 2048**2)
    assert np.all(total[:, 0] * total[:, 3] == total[:, 1] * total[:, 2])
    indices = np.zeros((15, 15), dtype=int)
    indices[np.triu_indices(15, 1)] = np.arange(15, f.shape[1])
    for i, j in combinations(range(15), 2):
        if i // 7 != j // 7:
            exact = table[:, i] + table[:, j] - 2 + 4 * ((a == 130) * 1 + (b == 130))
            np.testing.assert_array_equal(table[:, indices[i, j]], exact)
    for g in range(2):
        i = 7 * g
        active = (2 - table[:, indices[i, i + 1]]) // 2
        inactive_sum = (table[:, i] + table[:, i + 1]) // 2
        local = [(table[:, i] - table[:, i + 1]) // 2]
        local.extend(table[:, j] - inactive_sum for j in range(i + 2, i + 7))
        for j, k in combinations([i, *range(i + 2, i + 7)], 2):
            local.append(table[:, indices[j, k]] - (2 - active))
        _, first, cell = np.unique(
            np.column_stack([active, *local]), axis=0, return_index=True, return_inverse=True
        )
        score = total[group] @ theta[:, g]
        mass = total[group].sum(axis=1)
        assert np.all(score * mass[first[cell]] == mass * score[first[cell]])
    print(f"full rows={len(x)} two-row tables={len(total)} posterior identities passed")


def cube_labels(k, polynomial):
    """Binary polynomial arithmetic for the labels (j, j^3)."""
    q = 2**k

    def multiply(a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a >= q:
                a ^= polynomial
        return value

    return np.array([j * q + multiply(j, multiply(j, j)) for j in range(1, q)])


def entropy_witness():
    """Evaluate a lower certificate from one-dimensional characteristic functions."""
    for k, polynomial in [(5, 0x25), (7, 0x83), (9, 0x211)]:
        labels = cube_labels(k, polynomial)
        d, rows = 2**k - 1, 4**k
        dim = d * (d + 1) // 2
        i, j = np.triu_indices(d, 1)
        all_labels = np.r_[labels, labels[i] ^ labels[j]]
        assert len(np.unique(all_labels)) == dim and 0 not in all_labels
        # Walsh transform of the indicator of the singleton labels.
        sums = np.zeros(rows, dtype=np.int64)
        sums[labels] = 1
        for step in (2**i for i in range(2 * k)):
            block = sums.reshape(-1, 2 * step)
            left, right = block[:, :step], block[:, step:]
            left[:], right[:] = left + right, left - right
        h, counts = np.unique(sums, return_counts=True)
        x = np.r_[h, 2 * np.arange(d + 1) - d]
        weights = np.r_[counts / rows, [comb(d, i) / 2**d for i in range(d + 1)]] / 2
        xi = ((1 + x) ** 2 - (d + 1)) / (2 * (d + 1))
        assert abs(weights @ xi) < 1e-12
        assert abs(weights @ (xi**2) - dim / rows) < 1e-12
        assert min(xi) >= -0.5 and weights @ (xi**3) > 0.01 * np.sqrt(dim)
        ratios = []
        for n in (dim, 5 * dim, 17 * dim):
            # Frequency one. The orthogonal-complement noise has variance 1-D/K.
            signal = (weights @ np.exp(1j * xi / np.sqrt(n))) ** n
            signal *= np.exp(-(1 - dim / rows) / 2)
            # Characteristic function of uniform jitter after L^{-1} and projection.
            scale = np.pi * np.sqrt(rows * n)
            jitter = (
                np.sinc((2 - h) / scale) ** ((d + h) // 2)
                * np.sinc(h / scale) ** ((d - h) // 2)
                * np.sinc(2 / scale) ** (dim - d)
            )
            kl_lower = counts @ ((signal.imag * jitter) ** 2) / 2
            gap_lower = kl_lower - (4 * d + 24 * (dim - d)) / (24 * n)
            ratios.append(float(gap_lower * n / dim**2))
        if k == 9:
            assert min(ratios) > 0
        print(f"d={d} D={dim} scaled entropy lower bounds=" + ", ".join(f"{q:.8g}" for q in ratios))


if __name__ == "__main__":
    counts_by_table()
    two_blocks()
    entropy_witness()
