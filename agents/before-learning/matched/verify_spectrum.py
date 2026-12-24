"""Finite algebra checks for referee-spectrum.md, without manuscript routines."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, prod

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix


def equal(actual, target):
    np.testing.assert_allclose(actual, target, rtol=0, atol=1e-10)


def words(m, n):
    return np.array(list(product(range(m), repeat=n)))


def indicators(x, m):
    return (x[..., None] == np.arange(1, m)).astype(float)


def det(rows, column=None):
    if column is not None:
        rows = np.concatenate((rows, column[..., None]), axis=-1)
    return np.linalg.det(rows)


def balanced(m, size):
    n = m * size
    faces = list(combinations(range(n), m))
    rows = {s: j for j, s in enumerate(combinations(range(n), m - 1))}
    indices = [rows[f[:k] + f[k + 1 :]] for f in faces for k in range(m)]
    signs = np.tile((-1) ** np.arange(m), len(faces))
    matrix = csc_matrix((signs, indices, np.arange(0, len(signs) + 1, m)))
    f = np.array(faces)
    w = det(indicators(f // size, m), f % 2)
    result = linprog(-w, A_eq=matrix, b_eq=np.zeros(len(rows)), bounds=(-1, 1))
    assert result.success
    exact = size**m * np.abs((2 * words(2, m) - 1).sum(1)).mean() / 2
    equal(-result.fun, exact)
    print("balanced LP", m, size, len(faces), exact)


def urns(m):
    # One pair per probe group, plus a single terminal pair.
    n, p = 2 * m, m - 1
    x = words(m, n)
    s = (x[..., None] == np.arange(m)).sum(1)
    A = s.prod(1)
    rows = indicators(x, m)
    U = det(rows[:, : 2 * p : 2] - rows[:, 1 : 2 * p : 2]).round()
    choices = [2 * np.arange(p) + z for z in product((0, 1), repeat=p)]
    weight = 1 + s @ (1 + np.arange(m) ** 2)
    # Check the mate identity conditional on each histogram, path and gate.
    good = np.unique(s, axis=0, return_inverse=True)[1]
    count = 0
    for pick in choices:
        z = (-1) ** sum(pick % 2)
        xobs = x[:, pick]
        code = np.ravel_multi_index(xobs.T, (m,) * p)
        orientation = det(indicators(xobs, m) - 1 / m) * m
        missing = np.argmax((xobs[..., None] == np.arange(m)).sum(1) == 0, 1)
        gate = x[:, -2]
        predicted = (
            z
            * orientation
            * (s[np.arange(len(x)), missing] - (missing == gate))
            / (n - m)
        )
        cell = (good * m**p + code) * m + gate
        equal(np.bincount(cell, weights=U - predicted), 0)
        count += np.unique(cell).size
    # Verify all raw determinant shifts under a mixture, including off-block zeros.
    face_sign = {
        tuple(i) + (j,): (-1) ** (sum(i % 2) + j)
        for i in choices
        for j in range(n - 2, n)
    }
    F = list(combinations(range(n), m))
    for scaled in (False, True):
        t = np.ones(len(x)) if not scaled else np.sqrt(n / A.clip(1))
        for a in range(m):
            delta = np.zeros_like(x, dtype=float)
            delta[:, -2:] = (x[:, -2:] == a) * [1, -1]
            expected = np.average(t * A * (s[:, a] - 1), weights=weight)
            expected /= (n - m) * m * comb(n, m)
            for f in F:
                # The appended column is an integer difference, so round minors.
                v = det(rows[:, f], delta[:, f]).round()
                equal(
                    np.average(t * U * v, weights=weight),
                    expected * face_sign.get(f, 0),
                )
    print("urns", m, len(x), count, 2 * m * len(F))


def histograms(n, m):
    if m == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for z in histograms(n - i, m - 1):
                yield (i, *z)


def interpolation(m, u=7):
    s = (m * u - m + 1, *(1 for _ in range(m - 1)))
    nodes = list(histograms(m, m))
    B = [
        prod(
            Fraction(a - u * i, u * (i + 1)) for a, g in zip(s, gamma) for i in range(g)
        )
        for gamma in nodes
    ]
    assert sum(B) == 1

    def moment(z, powers):
        return prod(comb(a, k) for a, k in zip(z, powers))

    for powers in nodes:
        assert moment(s, powers) == sum(
            b * moment([u * g for g in gamma], powers) for gamma, b in zip(nodes, B)
        )
    assert B[nodes.index((1,) * m)] == Fraction(prod(s), u**m)
    print("interpolation", m, len(nodes))


def hidden(m):
    for n in range(m, 2 * m - 1):
        # Coordinates 0 and 1 are common. Other common labels agree in both sets.
        init = np.arange(n) % m
        F = np.arange(m)
        G = np.r_[np.arange(2 * m - n), np.arange(m, n)]
        init[m:] = np.arange(2 * m - n, m)
        z = words(2, n)
        x = np.where(z, np.arange(n) == 0, init)
        H = (-1) ** z.sum(1)
        h = [det(indicators(x[:, f], m), np.ones((len(x), m))).round() for f in (F, G)]
        equal(H @ (h[0] * h[1]), 2)
        equal(H @ ((h[0] + h[1]) ** 2), 8 if n == m else 4)
    print("depth", m, m - 1)


def observed(m, n, k):
    # Columns are hypergeometric laws of k draws from each possible urn.
    s = np.array(list(histograms(n, m)))
    table = np.array([[comb(i, j) for i in range(n + 1)] for j in range(k + 1)])
    V = np.array(list(histograms(k, m)))
    P = table[V[:, None, :], s[None, :, :]].prod(2) / comb(n, k)
    equal(P.sum(0), 1)
    return P, np.sqrt(s.prod(1)), s[:, 0] - 1


def down_up(m, n):
    for k in range(1, n + 1):
        P = observed(m, n, k)[0]
        # The two L2 spaces use normalized counting measures of different sizes.
        actual = np.linalg.svd(P, compute_uv=False) ** 2 * (P.shape[0] / P.shape[1])
        expected = []
        beta = 1
        for j in range(k + 1):
            expected.extend([beta] * comb(m + j - 2, j))
            beta *= (k - j) * (n + m + j) / ((k + m + j) * (n - j)) if j < k else 0
        equal(actual, expected)
    print("Pólya spectrum", m, n)


def radius_depth(m):
    for n in range(m + 1, 11):
        e = n - int((m == 2 and n % 2) or n == m + 1)
        for k in {e - 1, e, n - 1, n}:
            P, f, gate = observed(m, n, k)
            F = np.column_stack((f, f * gate))
            z = np.linalg.lstsq(P.T, F, rcond=None)[0]
            err = np.abs(P.T @ z - F).max(0)
            equal(err < 1e-10, [k >= e, k >= n])
    print("radius depth", m, 10 - m)


def ratio(m, n, k):
    P, f, gate = observed(m, n, k)
    out = []
    for label, v in enumerate((f, f * gate)):
        # Directly maximize the ratio over pairs of mixing laws.
        obj = -np.r_[v, np.zeros_like(v)]
        A = np.vstack((np.c_[P, -P], np.r_[np.zeros_like(v), v]))
        ans = linprog(obj, A_eq=A, b_eq=np.eye(1, len(A), len(A) - 1)[0])
        if k < m + label:
            assert ans.status == 3  # unbounded
            out.append("unbounded")
            continue
        assert ans.success
        # Compare with the optimal polynomial sandwich.
        D = np.block([[P.T, -v[:, None]], [-P.T, np.zeros((len(v), 1))]])
        dual = linprog(
            np.r_[np.zeros(len(P)), 1],
            A_ub=D,
            b_ub=np.r_[np.zeros_like(v), -v],
            bounds=(None, None),
        )
        assert dual.success
        equal(-ans.fun, dual.fun)
        if k == m:
            equal(dual.fun, np.sqrt((n / m) ** m / (n - m + 1)))
        out.append(round(float(dual.fun), 7))
    print("ratio", m, n, k, out)


def multiple_pairs():
    # Four possible pair-tuples on eight probes with two groups.
    x = words(3, 8)
    a, b, c = ((x == i).sum(1) for i in range(3))
    U = indicators(x[:, ::2], 3) - indicators(x[:, 1::2], 3)
    count = sum(
        abs(det(U[:, [i, j]])).round() for i, j in product(range(2), range(2, 4))
    )
    assert np.all(count * np.maximum.reduce([a, b, c]) <= a * b * c)
    print("tree bound", len(count), np.count_nonzero(count))


def cube8(a):
    # x^3+x+1 vanishes in this binary representation of GF(8).
    def times(x, y):
        out = 0
        while y:
            if y & 1:
                out ^= x
            y >>= 1
            x <<= 1
            if x & 8:
                x ^= 11
        return out

    return times(times(a, a), a)


def limited(m, r, extra):
    # A single pair per group, with an optional extra index bit in the last.
    p, k = m - 1, 2 * r + 1
    n = 2 * p
    col = [
        1 | (x << 1 if r >= 1 else 0) | (cube8(x) << 4 if r == 2 else 0)
        for x in range(n)
    ]
    Q = 2 * 8**r
    if extra:
        col[-1] |= Q
        Q *= 2
    assert all(
        np.bitwise_xor.reduce(I)
        for size in range(1, k + 1)
        for I in combinations(col, size)
    )
    Z = np.array([[(-1) ** ((s & u).bit_count()) for u in col] for s in range(Q)])
    x = words(m, n)
    # Integrate each independent T over the two reports in its group.
    mass = np.ones((len(x), Q))
    tilt = mass.copy()
    for g in range(p):
        y = x[:, 2 * g : 2 * g + 2]
        direction = (y == g + 1).astype(float) - (y == 0)
        a = direction[:, :1] * Z[:, 2 * g] / 2
        b = -direction[:, 1:] * Z[:, 2 * g + 1] / 2
        mass *= (1 + a * b) / m**2
        tilt *= (a + b) / m**2
    equal(mass.sum(0), 1)
    equal(tilt.sum(0), 0)
    theta = np.ones(Q)
    theta[0] = -1
    response = tilt @ theta / (Q * m)  # integrate the final report-one gate
    for I in combinations(range(n), min(k, n)):
        key = np.ravel_multi_index(x[:, I].T, (m,) * len(I))
        equal(np.bincount(key, weights=mass.mean(1)), m ** (-len(I)))
    full = {tuple(2 * np.arange(p) + z) for z in product((0, 1), repeat=p)}
    orbit = sum(Z[:, I].prod(1) for I in full) / len(full)
    assert np.mean(orbit**2) >= 2 ** (-p)
    for I in combinations(range(n), p):
        missing = tuple(i for i in range(n) if i not in I)
        sums = [
            a.reshape((m,) * n + (Q,)).sum(missing).reshape(-1, Q) for a in (mass, tilt)
        ]
        prob = sums[0].sum(1, keepdims=True)
        assert (sums[0] / prob).max() <= 3**p / Q
        assert (((sums[1] / prob) ** 2).sum(1) <= 3**p / Q).all()
        if I not in full:
            equal(sums[1], 0)
        expected = 0
        if I in full:
            expected = (
                (-1) ** sum(I) * (theta @ Z[:, I].prod(1)) / (Q * m * (2 * m) ** p)
            )
        equal(det(indicators(x[:, I], m)) @ response, expected)
    for I in combinations(range(n), p - 1):
        missing = tuple(i for i in range(n) if i not in I)
        equal(tilt.reshape((m,) * n + (Q,)).sum(missing), 0)
    # Test projected moments directly on the probes before adjoining terminals.
    S = np.array(list(combinations(range(n), m)))
    h = det(indicators(x[:, S], m), np.ones((len(x), len(S), m)))
    lam = np.linalg.eigvalsh((h.T * mass.mean(1)) @ h).max() / n
    if (m, r, extra) == (3, 1, False):
        assert lam > 2 / 27 + 1e-8
    if (m, r, extra) == (3, 1, True):
        equal(lam, 2 / 27)
    print("limited", m, k, Q, len(x), round(float(lam), 8))


if __name__ == "__main__":
    multiple_pairs()
    for m in (2, 3, 4):
        balanced(m, 4)
        urns(m)
    for m in range(2, 7):
        interpolation(m)
        hidden(m)
        if m <= 4:
            radius_depth(m)
    for m, n in [(2, 48), (3, 18)]:
        for k in [m, m + 1, 6, 9]:
            ratio(m, n, k)
    for m, n in [(2, 24), (3, 12), (4, 9)]:
        down_up(m, n)
    for args in [
        (2, 0, False),
        (3, 1, False),
        (3, 1, True),
        (4, 1, False),
        (4, 2, False),
        (4, 2, True),
    ]:
        limited(*args)
