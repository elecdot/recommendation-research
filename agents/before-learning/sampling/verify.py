"""Finite checks for the sampling and width results.

These tests are collected from the original drafts and their independent
reports, which record the derivations. One test uses synthetic random
arrays (fixed seed 37). The other examples are exhaustive and finite.
"""

from __future__ import annotations

import io
import json
from contextlib import redirect_stdout


def subsample():
    """From alphabet.md, check 1."""
    from fractions import Fraction as F
    from itertools import combinations, product

    def dot(x, y):
        return (x & y).bit_count() % 2

    for h in (1, 2):
        D = range(2**h)
        questions = list(product(range(h), range(h), (0, 1)))
        values = {
            tuple(
                max(
                    sum(dot(a, w) == (b[w] >> l & 1) for w in D)
                    for a in D
                    if (a >> k & 1) == sign
                )
                for l, k, sign in questions
            )
            for b in product(D, repeat=len(D))
        }
        for s in range(1, len(questions) + 1):
            scores = [
                max(sum(v[i] for i in S) for v in values)
                for S in combinations(range(len(questions)), s)
            ]
            assert F(sum(scores), len(scores) * s * len(D)) == 1 - F(
                s - 1, 4 * (2 * h * h - 1)
            )
        print(h, len(values), len(questions))

    for h in (1, 2, 3):
        D = range(1, 2**h)
        for mat in product(range(2**h), repeat=h):
            images = [sum(dot(row, y) << i for i, row in enumerate(mat)) for y in D]
            size = len(set(images) | {0})
            corr = F(sum((-1) ** dot(x, v) for x in D for v in images), len(D) ** 2)
            assert corr <= F(1, size)
        print(h, 2 ** (h * h))


def spectral_increments():
    """From alphabet.md, check 2."""
    import numpy as np

    def divergence(p, q):
        return np.sum(p * np.log(p / q), axis=-1)

    rng = np.random.default_rng(37)
    for trial in range(500):
        nr, nc = rng.integers(2, 12, size=2)
        A = rng.uniform(-1, 1, size=(nr, nc))
        p = rng.dirichlet(np.ones(nr), size=5)
        q = rng.dirichlet(np.ones(nc), size=5)
        w = rng.dirichlet(np.ones(5))
        p0, q0 = w @ p, w @ q
        B = np.sqrt(p[:, :, None] * q[:, None, :]) * A
        B0 = np.sqrt(p0[:, None] * q0[None, :]) * A
        F = np.cumsum(np.linalg.svd(B, compute_uv=False) ** 2, axis=1)
        F0 = np.cumsum(np.linalg.svd(B0, compute_uv=False) ** 2)
        assert np.all(
            w @ F + 2 * (w @ (divergence(p, p0) + divergence(q, q0))) >= F0 - 1e-12
        )
    print("500 refinements passed")


def full_matrix_mixture():
    """From referee-alphabet.md, check 1."""
    from fractions import Fraction as Q
    from itertools import product
    from math import prod

    def dot(x, y):
        return (x & y).bit_count() % 2

    for h, r in product((1, 2), (2, 5)):
        V = range(1 << h)
        matrices = list(product(V, repeat=h))
        XY = list(product(V[1:], repeat=2))

        def parity(F, x, y):
            return sum(dot(y, row) for i, row in enumerate(F) if (x >> i & 1)) % 2

        c = [Q(sum((-1) ** parity(F, x, y) for x, y in XY), len(XY)) for F in matrices]
        # Each state stores its null probability numerator and twice its
        # likelihood ratio under each F. Collapse all second-kind types.
        states = [((r - 1) * 2 * len(XY), [2] * len(matrices))]
        for x, y in XY:
            for bit in (0, 1):
                states.append(
                    (1, [2 + (-1) ** (bit + parity(F, x, y)) for F in matrices])
                )
        num = 0
        for sample in product(states, repeat=3):
            weights, vectors = zip(*sample)
            num += prod(weights) * sum(map(prod, zip(*vectors))) ** 2
        direct = Q(num, (r * 2 * len(XY)) ** 3 * (8 * len(matrices)) ** 2)
        assert direct == sum((1 + z / (4 * r)) ** 3 for z in c) / len(c)
        print(h, r, direct)


def conditional_product():
    """From referee-alphabet.md, check 2."""
    from fractions import Fraction
    from itertools import combinations, combinations_with_replacement, product
    from sys import version

    def partitions(items):
        if not items:
            yield ()
            return
        first, *rest = items
        for groups in partitions(rest):
            yield ((first,),) + groups
            for k, group in enumerate(groups):
                yield groups[:k] + ((first,) + group,) + groups[k + 1 :]

    def gap(scores, B):
        def avg(fn):
            return Fraction(sum(fn(*scores[i]) for i in B), len(B))

        d = avg(lambda x, y: x - y)
        p = avg(lambda x, y: x >= y)
        V = avg(lambda x, y: max(x - y, 0)) - p * d
        assert 0 <= max(d, 0) - p * d <= V
        return d, p, V

    chains = blocks = negative = positive = 0
    for scores in combinations_with_replacement(product((-1, 0, 1), repeat=2), 4):
        states = {
            B: gap(scores, B) for k in range(1, 5) for B in combinations(range(4), k)
        }
        for fine in partitions(range(4)):
            for coarse in partitions(fine):
                chains += 1
                for group in coarse:
                    A = tuple(sorted(sum(group, ())))
                    d, p, V = states[A]
                    total = covariance = 0
                    for B in group:
                        e, q, W = states[B]
                        step = max(e, 0) - max(d, 0)
                        assert p * (e - d) - V <= step <= q * (e - d) + W
                        total += len(B) * W
                        covariance += len(B) * (e - d) * (q - p)
                    assert len(A) * V == total + covariance
                    blocks += 1
                    negative += covariance < 0
                    positive += covariance > 0
    print(version.split()[0], chains, blocks, negative, positive)


def basis_mixture():
    """From referee-freegames.md, check 1."""
    from collections import Counter
    from fractions import Fraction as Q
    from itertools import combinations_with_replacement as multisets
    from itertools import product
    from math import comb

    def dot(a, b):
        return (a & b).bit_count() % 2

    for h in (1, 2):
        D = range(2**h)
        R = list(product(range(h), D[1:], (0, 1)))
        rowsets = list(multisets(range(len(R)), 3))
        T = [
            max(
                sum((-1) ** (dot(f[R[i][0]], R[i][1]) ^ R[i][2]) for i in I)
                for f in product(D, repeat=h)
            )
            for I in rowsets
        ]
        checks = 0
        for W in multisets(D, 4):
            e2 = max(abs(2 * sum(dot(w, a) for w in W) - 4) for a in D[1:])
            scores = {
                tuple(
                    max(
                        sum(dot(w, a) == (b >> l & 1) for w, b in zip(W, B))
                        for a in D
                        if dot(a, y) == z
                    )
                    for l, y, z in R
                )
                for B in product(D, repeat=len(W))
            }
            for I, t in zip(rowsets, T):
                opt = max(sum(v[i] for i in I) for v in scores)
                # opt = 12V, t = 3D and e2 = 8 eta. Use the sharper
                # right-hand side retaining the factor 1-D.
                assert 4 * abs(opt - (9 + t)) <= (3 - t) * e2
                checks += 1
        print("payoff", h, checks)
    for h in range(1, 5):
        D = range(2**h)
        hist = Counter()
        for g in product(D, repeat=h):
            k = g.count(0)
            c = Q(
                sum((-1) ** dot(row, y) for row in g for y in D[1:]), h * (len(D) - 1)
            )
            assert c == Q(len(D) * k - h, h * (len(D) - 1)) and c <= Q(k, h)
            hist[k] += 1
        assert all(
            hist[k] == comb(h, k) * (len(D) - 1) ** (h - k) for k in range(h + 1)
        )
        print("overlap", h, sum(hist.values()))


def clusters():
    """From referee-clustering.md, check 1."""
    from itertools import combinations, product

    def score(x):
        return sum(
            (
                1
                if i // 2 == j // 2
                else (-1) ** (i + j) * (1 if i // 4 == j // 4 else -1)
            )
            for i, j in combinations(range(12), 2)
            if x[i] == x[j]
        )

    print(
        max(map(score, product(range(2), repeat=12))),
        score((0, 1, 0, 1, 1, 2, 1, 2, 2, 0, 2, 0)),
    )


def relaxation():
    """From referee-algorithm.md, check 1."""
    from collections import Counter
    from fractions import Fraction as F
    from itertools import product

    bits = range(2)
    words = list(product(bits, repeat=3))
    questions = list(product(range(3), bits, bits))

    def ok(x, z, a, s, b):
        return a[1] == s and a[0] == b[x] and sum(b) % 2 == z

    def score(f, g, h):
        return sum(ok(x, z, f[x], g[y], h[z]) for x, y, z in questions)

    strategies = product(
        product(list(product(bits, bits)), repeat=3),
        product(bits, repeat=2),
        product(words, repeat=2),
    )
    print(F(max(score(*t) for t in strategies), len(questions)))
    for j in [0, 1]:
        scores, gaps = [], []
        for x, y, z in questions:
            for c in product(*(range(3), bits, bits, bits)[: 4 * j]):
                law = [
                    ((b[x], s), s, b)
                    for b, s in product(words, bits)
                    if sum(b) % 2 == z and (not j or (b[c[0]], s) == c[2:])
                ]
                assert all(ok(x, z, *t) for t in law)
                n = len(law)
                r, g, h = [Counter(row) for row in zip(*law)]
                scores.append(
                    F(
                        sum(
                            r[a] * g[s] * h[b]
                            for a, s, b in product(r, g, h)
                            if ok(x, z, a, s, b)
                        ),
                        n**3,
                    )
                )
                ratios = {F(n * n, r[a] * g[s] * h[b]) for a, s, b in law}
                assert ratios in ({1}, {2}, {4})
                gaps.append({1: 0, 2: 1, 4: 2}[ratios.pop()])
        print(j, len(scores), sum(scores) / len(scores), F(sum(gaps), len(gaps)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    values = {}
    for check in (
        subsample,
        spectral_increments,
        full_matrix_mixture,
        conditional_product,
        basis_mixture,
        clusters,
        relaxation,
    ):
        buf = io.StringIO()
        with redirect_stdout(buf):
            check()
        values[check.__name__] = buf.getvalue().splitlines()
    print(json.dumps(values, indent=2))
