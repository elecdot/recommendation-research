"""Deterministic finite checks for the large-arity results.

Independent synthetic examples and the arithmetic tests in the draft
are kept together here for one-command replication.
"""

import io
import json
from contextlib import redirect_stdout


def base():
    from fractions import Fraction as F
    from itertools import product
    from math import comb
    from sys import version

    def prob(n, k):
        return F(comb(n, k) * 2 ** (n - k), 3**n)

    def avg(n, f):
        return sum(prob(n, k) * f(k) for k in range(n + 1))

    def U(n, k, j, f):
        return F(
            sum(comb(k, t) * comb(n - k, j - t) * f[t] for t in range(j + 1)),
            comb(n, j),
        )

    print(version.split()[0])
    checks = 0
    for j in range(2, 6):
        n = 2 * j + 1
        for K in product((-1, 1), repeat=j + 1):
            theta = avg(j, lambda i, K=K: K[i])
            E = [
                avg(
                    a,
                    lambda s, a=a, j=j, K=K: (
                        (-1) ** (a - s) * 2**s * avg(j - a, lambda index: K[index + s])
                    ),
                )
                ** 2
                / 2**a
                for a in range(j + 1)
            ] + [0]
            assert sum(comb(j, a) * E[a] for a in range(j + 1)) == 1
            predicted = sum(
                (comb(j - 1, a - 1) ** 2 * E[a] + comb(j - 1, a) ** 2 * E[a + 1])
                / comb(n, a)
                for a in range(1, j + 1)
            )
            direct = 0
            for h in (0, 1, 2):
                L = K[h : h + j] if h < 2 else tuple((-1) ** i for i in range(j))
                mu = avg(j - 1, lambda i, L=L: L[i])
                err = avg(
                    n,
                    lambda k, n=n, j=j, L=L, K=K, mu=mu, theta=theta: (
                        (U(n, k, j - 1, L) - U(n, k, j, K) - mu + theta) ** 2
                    ),
                )

                def v(z, j=j, L=L, K=K, mu=mu, theta=theta):
                    return (j - 1) * (
                        avg(j - 2, lambda index: L[index + z]) - mu
                    ) - j * (avg(j - 1, lambda index: K[index + z]) - theta)

                s2 = avg(1, lambda z, v=v: v(z) ** 2)
                assert 0 <= err - s2 / n <= F(4 * j * j, n * n)
                if h < 2:
                    direct += prob(1, h) * err
            assert predicted == direct
            checks += 1
    print("projections", checks)

    def dot(w, y):
        return (w & y).bit_count() % 2

    for M, h in ((1, 1), (2, 1), (1, 2)):
        D = range(2**h)
        lists = list(product(D, repeat=M * h))
        I = list(product(range(M * h), D[1:]))
        states = [
            tuple(
                2 + (-1) ** (s + dot(a[i], y) + dot(b[j], z))
                for a, b in product(lists, repeat=2)
            )
            for (i, y), (j, z), s in product(I, I, (0, 1))
        ]
        second = F(
            sum(sum(map(int.__mul__, p, q)) ** 2 for p, q in product(states, repeat=2)),
            (4 * len(lists) ** 2 * len(states)) ** 2,
        )
        X = [F(2**h * f.count(0) - M * h, M * h * (2**h - 1)) for f in lists]
        assert (
            second
            == sum((1 + x * y / 4) ** 2 for x, y in product(X, repeat=2))
            / len(lists) ** 2
        )
        print("mixture", M, h, second)

    checks = 0
    for k in (8, 10, 17, 27, 50):
        n = k * k
        j = (k + 7) // 8 - 1

        def B(a, n=n, j=j, k=k):
            return F(
                sum(comb(a, t) * comb(n - a, k - t) for t in range(j + 1, k + 1)),
                comb(n, k),
            )

        for a in range(n):
            assert B(a + 1) - B(a) == F(
                k * comb(a, j) * comb(n - 1 - a, k - 1 - j), n * comb(n - 1, k - 1)
            )
            checks += 1
    print("slopes", checks)

    tests = good = 0
    for g1, g2, G1, G2, s1, s2 in product(
        range(-2, 3), range(-2, 3), range(-3, 4), range(-3, 4), range(4), range(4)
    ):
        # Units here give tolerance one and penalty coefficient two.
        raw = [g1 - 2 * s1, g2 - 2 * s2]
        proxy = [G1 - 2 * s1, G2 - 2 * s2]
        P = max(0, G1 - g1 - 1, G2 - g2 - 1)
        Fmax = max(max(proxy), max(raw) + P - 1)
        assert abs(Fmax - P - max(raw)) <= 1
        tests += 1
        if max(abs(G1 - g1), abs(G2 - g2)) <= 1:
            assert P == 0 and Fmax == max(proxy)
            for a, b in product(range(2), repeat=2):
                if proxy[a] == max(proxy) and (g1, g2)[b] == max(g1, g2):
                    assert (s1, s2)[a] <= (s1, s2)[b] + 1
            good += 1
    print("maxima", tests, good)
    tests = 0
    for m in range(5, 21):
        for v in range(20):
            p = F(v, 19 * m * m)
            weights = [comb(m, i) * p**i * (1 - p) ** (m - i) for i in range(m + 1)]
            A = sum(w * min(i, 4) / 4 for i, w in enumerate(weights))
            rest = sum(w * max(i - 4, 0) / m for i, w in enumerate(weights))
            assert p == 4 * A / m + rest and rest <= m**4 * p**5 <= F(1, m**6)
            tests += 1
    print("recurrence", tests)


def graphs():
    from collections import Counter
    from fractions import Fraction as F
    from itertools import permutations, product
    from math import comb, perm

    def bit(i, j):
        return 1 << (3 * i + j - 3) if i < 3 <= j < 6 else 0

    draws = Counter()
    for b, c, a, d, e, f in permutations(range(7), 6):
        hits = bit(a, e) | bit(a, f) | bit(d, e) | bit(d, f)
        draws[b < c, (1 << a) | (1 << d), hits] += 1
    assert all(v == draws[not t, R, H] for (t, R, H), v in draws.items())
    for G in range(512):
        deg = [sum(bool(G & bit(i, j)) for j in range(3, 6)) for i in range(3)]
        deg += [sum(bool(G & bit(i, j)) for i in range(3)) for j in range(3, 6)]
        E = G.bit_count()
        A = sum((d > 0) << i for i, d in enumerate(deg[:3]))
        W = sum(d * (d - 1) for d in deg)
        mu = F(4 * E, perm(7, 2))
        m2 = mu + F(4 * W, perm(7, 3)) + F(4 * (E * (E - 1) - W), perm(7, 4))
        z1 = z2 = bad = paid = 0
        for (t, R, H), v in draws.items():
            z = (G & H).bit_count()
            z1 += v * z
            z2 += v * z * z
            bad += v * (z > 0)
            paid += v * (bool(A & R) if t else z == 0)
        N = perm(7, 6)
        assert z1 == N * mu and z2 == N * m2 and bad * z2 >= z1 * z1
        assert 2 * paid == N * (2 - F(comb(7 - A.bit_count(), 2), 21)) - bad
    print("defect graphs", G + 1)

    # Rows 0 and 1, pools {2,3,4}, {5,6,7}, both with words 0,1,1.
    rows = []
    for T in permutations(range(8), 4):
        i = [x for x in T if x < 2]
        a = [x for x in T if 2 <= x < 5]
        b = [x for x in T if x >= 5]
        if len(i) == 1 and a and b:
            rows.append((i[0], a[0], b[0], tuple(sorted(T))))
    counts = Counter((i, a, b) for i, a, b, S in rows)
    assert len(counts) == 18 and len(set(counts.values())) == 1
    for p in (0, 1):
        scores = []
        for x in product(range(2), repeat=8):

            def passes(i, j, x=x, p=p):
                word = (j - 2) % 3 != 0
                ans = x[i] ^ (i * p if j >= 5 else 0)
                return (word & ans) == x[j]

            B = [S for i, a, b, S in rows if not (passes(i, a) and passes(i, b))]
            assert len(B) <= 24 * len(set(B))
            scores.append((len(B), len(set(B))))
        print(
            "parity",
            p,
            "labelings",
            len(scores),
            "min violations",
            *map(min, zip(*scores)),
        )


def corrections():
    from fractions import Fraction as Q
    from itertools import product
    from math import comb

    counts = [0, 0, 0, 0]
    # Score units 1/64, e=1/64 and gamma=1/8.
    for g0, g1, a0, a1, s0, s1 in product(*([range(-2, 3)] * 4 + [range(4)] * 2)):
        g, G, s = [g0, g1], [a0, a1], [s0, s1]
        u = [x - 8 * (1 + y) for x, y in zip(g, s)]
        v = [x - 8 * (1 + y) for x, y in zip(G, s)]
        P = max(0, max(y - x - 1 for x, y in zip(u, v)))
        F = max(max(v), max(u) + P - 1)
        distributed = (
            v + [x - 1 for x in u] + [x + y - z - 2 for x in u for y, z in zip(v, u)]
        )
        assert F == max(distributed) and abs(F - P - max(u)) <= 1
        assert abs(F - P - max(g)) <= 1 + 8 * (1 + max(s))
        counts[0] += 1
        if max(abs(y - x) for x, y in zip(g, G)) > 1:
            continue
        assert P == 0 and F == max(v)
        counts[1] += 1
        for i, a in product(range(2), repeat=2):
            if g[i] == max(g) and v[a] == max(v):
                assert 8 * (s[a] - s[i]) <= 2
                counts[2] += 1
                counts[3] += g[0] == g[1]
    print("all, good, winner pairs, pairs with raw tie", *counts)

    checks = 0
    for m in [5, 6, 8, 11, 16]:
        for p in [Q(0), Q(1, 2 * m * m), Q(1, m * m), Q(1, 2), Q(1)]:
            mass = [comb(m, j) * p**j * (1 - p) ** (m - j) for j in range(m + 1)]
            main = sum(Q(min(j, 4), 4) * w for j, w in enumerate(mass))
            tail = sum(Q(max(0, j - 4), m) * w for j, w in enumerate(mass))
            assert p == Q(4, m) * main + tail and tail <= m**4 * p**5
            assert p > Q(1, m * m) or tail <= Q(1, m**6)
            checks += 1
    print("binomial corrections", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Rerun with assertions enabled.")
    result = {}
    for check in (base, graphs, corrections):
        buf = io.StringIO()
        with redirect_stdout(buf):
            check()
        result[check.__name__] = buf.getvalue().splitlines()
    print(json.dumps(result, indent=2))
