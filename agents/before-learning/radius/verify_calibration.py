"""Finite checks of the projected signs, imbalance steps and gate argument."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, prod

import numpy as np
from exact_binary import value


def basis(n, m):
    faces = list(combinations(range(n), m))
    sub = {u: k for k, u in enumerate(combinations(range(n), m - 1))}
    d = np.zeros((len(sub), len(faces)), dtype=np.int64)
    for t, u in enumerate(faces):
        for j in range(m):
            d[sub[u[:j] + u[j + 1 :]], t] = (-1) ** (m - j - 1)
    proj = n * np.eye(len(faces), dtype=np.int64) - d.T @ d
    assert np.array_equal(d @ proj, np.zeros_like(d))
    assert np.array_equal(proj @ proj, n * proj)
    return np.array(faces), proj


def counts(n, m):
    for cuts in combinations(range(1, n), m - 1):
        yield np.diff((0, *cuts, n))


def calibration(n, m):
    faces, proj = basis(n, m)
    # Use uncentered columns in all minors. Work with integer determinants
    # of 0/1 matrices of order <= 4, rounded to the nearest integer.
    checked = 0
    for s in counts(n, m):
        x = np.repeat(np.arange(m), s)
        test = np.column_stack((x[:, None] == np.arange(1, m), np.ones(n)))
        minors = np.rint(np.linalg.det(test[faces])).astype(np.int64)
        selectors = (faces[:, :, None] == np.arange(n)).sum(1)
        # Columns can be computed also by set rewards, by the cycle identity.
        forms = proj @ (minors[:, None] * selectors)
        assert not forms.sum(1).any()
        for a in range(m):
            assert not forms[:, x == a].sum(1).any()
        a = prod(s)
        assert np.array_equal((forms * forms).sum(0), n * (a - a // s[x]))
        original = []
        for j in range(n):
            test[:, -1] = np.arange(n) == j
            y = np.rint(np.linalg.det(test[faces])).astype(np.int64)
            original.append(y)
        assert np.array_equal(forms, proj @ np.stack(original).T)
        # Rotate omitted colors, checking all individual vectors.
        for omitted in range(m):
            order = [k for k in range(m) if k != omitted]
            test[:, : m - 1] = x[:, None] == order
            for j in range(n):
                test[:, -1] = np.arange(n) == j
                y = np.rint(np.linalg.det(test[faces])).astype(np.int64)
                assert np.array_equal(proj @ y, (-1) ** omitted * forms[:, j])
                checked += 1
    return checked


def imbalance():
    cases = 0
    for n in range(4, 81):
        a = (n - 1) // 2
        for j in range(1, a + 1):
            den = comb(2 * a + 1, 2 * j)
            odd = Fraction(2 * j * comb(a, j) ** 2, den)
            for s in (2 * j, 2 * j - 1):
                assert (2 * a) * value(2 * a + 1, s) == odd
                even = Fraction(n - 1) * value(n, s)
                if n % 2 == 0:
                    prev = 0 if s == 1 else 2 * a * value(2 * a + 1, s - 1)
                    assert even == (odd * (n - s) + prev * s) / n
                cases += 1
    return cases


def sparse_gate(m):
    # l=1 pair in each probe group, one terminal pair and two unused items.
    # Keep every nonzero sign configuration and every ordered report tuple.
    p, n = m - 1, 2 * m + 2
    matrices = []
    for restricted in combinations(range(n), m):
        for ones in combinations(restricted, 2):
            remainder = sorted(set(restricted).difference(ones))
            for colors in permutations(range(2, m)):
                row = np.zeros(n, dtype=int)
                row[list(ones)] = 1
                row[remainder] = colors
                matrices.append(row)
    x = np.array(matrices)
    assert len(x) * 2 == factorial(n) // factorial(n - m)
    z = (x[:, :, None] == np.arange(1, m)).astype(int)
    u = np.rint(np.linalg.det(z[:, : 2 * p : 2] - z[:, 1 : 2 * p : 2])).astype(int)
    tilt4 = np.zeros_like(x)
    for j, sign in ((2 * p, 1), (2 * p + 1, -1)):
        tilt4[:, j] = sign * u * (x[:, j] == 1)
    assert np.abs(tilt4).max() == 1
    w = np.concatenate((z, tilt4[:, :, None]), 2)
    faces, proj = basis(n, m)
    signed_count = np.zeros(len(faces), dtype=np.int64)
    totals = defaultdict(int)
    for i, f in enumerate(faces):
        signed_count[i] = round(np.linalg.det(w[:, f]).sum())
        if list(f // 2) == list(range(m)):
            assert signed_count[i] == (-1) ** int(f.sum()) * factorial(p)
        else:
            assert signed_count[i] == 0
        for j in f:
            if j // 2 != p:
                continue
            probes = f[f != j]
            key = x[:, probes] @ (m ** np.arange(p))
            signed = np.bincount(key, weights=tilt4[:, j], minlength=m**p)
            for key_id in np.flatnonzero(signed):
                word = [(key_id // m**i) % m for i in range(p)]
                assert len(set(word)) == p
                assert abs(signed[key_id]) == 1
                assert list(probes // 2) == list(range(p))
                totals[tuple(word)] += 1
    assert np.array_equal(proj @ signed_count, n * signed_count)
    assert len(totals) == factorial(m)
    for f in combinations(range(n), p):
        for j in f:
            if j // 2 == p:
                key = x[:, f] @ (m ** np.arange(p))
                assert not np.bincount(key, weights=tilt4[:, j]).any()
    return len(x), int(np.count_nonzero(signed_count)), sum(totals.values())


if __name__ == "__main__":
    print(
        "projection and column checks",
        sum(calibration(n, m) for m in (2, 3, 4) for n in range(m + 1, 10)),
    )
    print("binary steps", imbalance())
    for m in (2, 3, 4):
        print("gate m, tables, active faces, informative paths", m, *sparse_gate(m))
