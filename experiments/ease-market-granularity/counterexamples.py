"""Algebraic stress tests. Each image of a binary design is also checked at ridge 256."""

import numpy as np
from common import RIDGE
from nulls import fit_bank
from recovery import exact, recover
from scipy import sparse


def design(t, records):
    x = np.zeros((len(records), t), dtype=np.float64)
    for i, ids in enumerate(records):
        x[i, list(ids)] = 1
    return x


def magnitude_location():
    profiles = []
    for first in (2, 3, 4):
        pair = [(1, first), tuple(i for i in (2, 3, 4) if i != first)]
        records = (
            [(0, i, j) for i, j in pair]
            + [(0, i) for i in range(1, 5) for _ in range(2)]
            + [(i,) for i in range(1, 5)]
        )
        x = design(5, records).astype(np.int64)
        b = np.full((5, 5), -12, dtype=np.int64)
        np.fill_diagonal(b, 0)
        b[0, 1:] = 24
        b[1:, 0] = 31
        for i, j in pair:
            b[i, j] = b[j, i] = -2
        a = x.T @ x + np.eye(5, dtype=np.int64)
        np.testing.assert_array_equal(
            a @ (62 * np.eye(5, dtype=np.int64) - b), np.diag([310, 240, 240, 240, 240])
        )
        profiles.append((x, b))
    x0, b0 = profiles[0]
    winners = set()
    for x, b in profiles:
        np.testing.assert_array_equal(x.sum(1), x0.sum(1))
        np.testing.assert_array_equal(x.sum(0), x0.sum(0))
        np.testing.assert_array_equal(b > 0, b0 > 0)
        np.testing.assert_array_equal(b < 0, b0 < 0)
        for axis in (0, 1):
            np.testing.assert_array_equal(np.sort(b, axis=axis), np.sort(b0, axis=axis))
        # Scaling every row multiplicity and the ridge by the same factor preserves the equation.
        bank = sparse.block_diag([sparse.csr_matrix(b)] * 80, format="csr")
        bank.eliminate_zeros()
        assert bank.nnz == 1600 and bank.shape == (400, 400)
        h = np.r_[1, 5 * np.arange(1, 25), 125 + np.arange(1, 5)]
        score = np.asarray(abs(bank[h]).sum(axis=0)).ravel()
        score[h] = -1
        order = np.argsort(-score, kind="stable")
        assert len(h) == 29 and score[order[99]] == 12 and score[order[100]] == 2
        winners.add(tuple(sorted(set(order[:100]) & {2, 3, 4})))
    assert len(winners) == 3
    assert 2**126 < 3**80 <= 2**127
    print(
        "All three matchings pass integer normal equations. Different exact top-100 sets",
        sorted(winners),
    )


def path_gap():
    x = design(28, [(1, 3), (0, 1, 3), (0, 1), (0, 2), (0, 1, 2)] + [(i,) for i in range(4, 28)])
    x = sparse.csr_matrix(np.repeat(x, RIDGE, axis=0))
    b = exact(x, np.arange(28)).T
    p = np.maximum(0.0, b)
    assert abs(b[2, 3] + 1 / 7) < 1e-14 and abs((p @ p)[2, 3]) < 1e-14
    fit, _ = fit_bank(x)
    assert fit.nnz == 8
    clipped = fit.maximum(0)
    assert (clipped @ clipped)[2, 3] == 0 and fit[2, 3] < 0
    print("The positive graph's two-pass score misses a genuine negative entry.")


def cropped_regression():
    first = design(5, [(0, 1, 3), (0, 1, 3), (2, 4), (0, 1, 2), (0, 1, 2, 4)])
    second = design(6, [(0, 1, 5), (0, 1, 3, 4, 5), (0, 1, 2, 3)])
    x = sparse.block_diag(
        (sparse.csr_matrix(first), sparse.csr_matrix(second), sparse.eye(24)), format="csr"
    )
    x = sparse.vstack([x] * 256, format="csr")
    bank, rec = fit_bank(x)
    assert bank.nnz == 16 and abs(rec["cutoff"] - 2 / 7) < 1e-7
    b = exact(x, np.arange(35)).T
    np.testing.assert_allclose(b[:5, 2], [12 / 51, 12 / 51, 0, -16 / 51, 26 / 51], atol=1e-14)
    np.testing.assert_allclose(
        b[5:11, 10], [10 / 32, 10 / 32, -9 / 32, -2 / 32, 7 / 32, 0], atol=1e-14
    )
    q = bank.maximum(0)
    q.eliminate_zeros()
    r, z, stats = recover(x.T.tocsr(), np.arange(35), q.T.tocsr())
    assert bank[3, 2] < 0 and z[2, 3] == 0 and r[2, 3] == 0
    assert bank[7, 10] == 0 and abs(z[10, 7] - 5 / 16) < 1e-12 and z[10, 7] > rec["cutoff"]
    print("A 35-item design gives both false deletion and false inclusion.", stats[:, 3].max())


if __name__ == "__main__":
    magnitude_location()
    path_gap()
    cropped_regression()
