"""Independent rational checks of the two sides of weights.tex."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, perm, prod


@cache
def indices(d, k):
    return tuple(x for x in product(range(k + 1), repeat=d) if sum(x) <= k)


def multiply(p, q, k):
    out = defaultdict(Q)
    for a, u in p.items():
        for b, v in q.items():
            if sum(a) + sum(b) <= k:
                out[tuple(i + j for i, j in zip(a, b))] += u * v
    return {a: u for a, u in out.items() if u}


def jet_columns(rows, directions, k, *, log=False):
    """Compare z-1 jets with division to log jets cleared of denominators."""
    d = len(rows[0])
    zero = (0,) * d
    one = {zero: Q(1)}
    coeff = {}
    for b in indices(d, k):
        coeff[b] = [
            prod(
                Q(x**j if log else prod(x - i for i in range(j)), factorial(j))
                for x, j in zip(row, b)
            )
            for row in rows
        ]

    def transform(mass):
        out = {b: sum(u * v for u, v in zip(mass, c)) for b, c in coeff.items()}
        return {b: u for b, u in out.items() if u}

    den = sum(range(1, len(rows) + 1))
    f = transform([Q(i, den) for i in range(1, len(rows) + 1)])
    gs = [transform(v) for v in directions]
    if not log:
        residual = {b: -u for b, u in f.items() if b != zero}
        inv = dict(one)
        for _ in range(k):
            inv = one | multiply(inv, residual, k)
        assert multiply(f, inv, k) == one
        gs = [multiply(g, inv, k) for g in gs]

    columns = []
    for a in indices(len(gs), k):
        if not sum(a):
            continue
        value = one
        for count, g in zip(a, gs):
            for _ in range(count):
                value = multiply(value, g, k)
        if log:
            # Multiplication by F^k preserves every high-degree noise span.
            for _ in range(k - sum(a)):
                value = multiply(value, f, k)
        columns.append((a, value))
    return columns, [b for b in coeff if b != zero]


def rank_squared(data, payoff, widths, n, markets, reverse=False):
    """Square weights to handle non-square n and market counts exactly."""
    columns, noise = data
    weighted = []
    for a, jet in columns:
        s = n ** (sum(a) - 1) * prod(h**j for h, j in zip(widths, a))
        if s:
            target = payoff[a.index(1)] if sum(a) == 1 else 0
            weighted.append((s**2, dict(jet), Q(target)))
    for b in noise:
        weighted.append((Q(n ** sum(b), n**2 * markets), {b: Q(1)}, Q()))
    if reverse:
        weighted.reverse()
    basis = {}
    for weight, jet, target in sorted(weighted, key=lambda c: -c[0]):
        while jet:
            pivot = max(jet) if reverse else min(jet)
            scale = jet[pivot]
            if pivot not in basis:
                basis[pivot] = ({b: u / scale for b, u in jet.items()}, target / scale)
                break
            row, value = basis[pivot]
            for b, u in row.items():
                jet[b] = jet.get(b, 0) - scale * u
                if not jet[b]:
                    del jet[b]
            target -= scale * value
        else:
            if target:
                return weight
    return Q()


V = ((-1, 1, 0, 0), (1, -2, 1, 0), (-1, 3, -3, 1))
SCALAR = [(i,) for i in range(4)]


def ranks():
    n = 36
    k = 5
    counts = (1, n, 373, n**2, n**3, n ** (k - 1))
    drift = (Q(), Q(1, n**3), Q(1, 2 * n), Q(1, n), Q(1, 6))
    cases = 0

    def test(models, payoff, widths, b, expected=None):
        nonlocal cases
        outcomes = {
            rank_squared(model, payoff, widths, n, b, bool(i % 2))
            for i, model in enumerate(models)
        }
        assert len(outcomes) == 1, (widths, payoff, b, outcomes)
        if expected is not None:
            assert outcomes == {expected}, (widths, payoff, b, outcomes, expected)
        cases += 1

    scalar = [
        jet_columns(SCALAR, V, k),
        jet_columns([(6 * i - 5,) for i in range(4)], V, k, log=True),
        jet_columns([(2 * i - 1, 4 - 6 * i) for i in range(4)], V, k),
    ]
    for h, b in product(drift, counts):
        bounds = (
            min(h**2, Q(1, n * b)),
            min(1, max((n * h**2) ** 2, Q(1, b))),
            min(1, max((n * h) ** 2, Q(n, b))),
        )
        for j, bound in enumerate(bounds):
            test(scalar, [i == j for i in range(3)], (h, 1, 1), b, bound)

    pair = [(0, 0), (1, 0), (0, 1), (1, 1)]
    directions = (V[0], (-1, 0, 1, 0), (1, -1, -1, 1))
    models = [jet_columns(pair, directions, k, log=flag) for flag in (False, True)]
    for h, g, b in product(drift, drift, counts):
        test(models, (0, 0, 1), (h, g, 1), b, max(Q(1, b), (n * h * g) ** 2))

    # Neither of these two directions is hidden, but their difference is.
    oblique = [tuple(x + sign * y for x, y in zip(V[0], V[2])) for sign in (-1, 1)]
    models = [jet_columns(SCALAR, oblique, k, log=flag) for flag in (False, True)]
    for h, g, b in product(drift, drift, counts):
        limit = min(max(h, g) ** 2, Q(1, n * b)) if h * g == 0 else None
        test(models, (-1, 1), (h, g), b, limit)

    for rows in ([()] * 4, [(2,)] * 4, [(0,), (1,), (4,), (4,)]):
        model = jet_columns(rows, [(0, 0, -1, 1)], k)
        for h in drift:
            test([model], (1,), (h,), n**4, h**2)
    print("rank cases", cases)
    small = jet_columns(SCALAR, [V[2]], 2)
    large = jet_columns(SCALAR, [V[2]], 3)
    a, b = [rank_squared(j, (1,), (1,), n, n**2) for j in (small, large)]
    assert (a, b) == (1, Q(1, n))
    print("outside K=2 budget, squared R2 and R3", a, b)


def convolution(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return tuple(out)


@cache
def fixed_power(base, k):
    return (1,) if k == 0 else convolution(fixed_power(base, k - 1), base)


def adjoint(n):
    """Integrate the differentiated density itself, without integration by parts."""
    k = 3
    widths = (Q(1, 8 * n), Q(1, 48), Q(1, 64))
    assert all(
        sum(abs(v[j]) * 2 * h for v, h in zip(V, widths)) < Q(1, 4)
        for j in range(4)
    )
    f0 = (Q(1, 4),) * 4
    zero = (0, 0, 0)

    @cache
    def moment(h, a, shift_degree, m):
        # Integrate x^m (-d/dx)^(a+l) [(-x)^l (1-x^2/h^2)^k] on [-h,h].
        def integral(power):
            return Q(2, power + 1) if power % 2 == 0 else Q()

        norm = sum((-1) ** j * comb(k, j) * integral(2 * j) for j in range(k + 1))
        val = sum(
            (-1) ** (a + j)
            * comb(k, j)
            * perm(2 * j + shift_degree, a + shift_degree)
            * integral(2 * j - a + m)
            for j in range(k + 1)
            if 2 * j >= a
        )
        return val * h ** (m - a) / norm

    def integrated(power, a=zero, shift=zero, uniform=False):
        out = [Q()] * (3 * power + 1)
        for m in indices(3, power):
            if uniform:
                if any(d % 2 for d in m):
                    continue
                mass = prod((2 * h) ** d / (d + 1) for h, d in zip(widths, m))
            else:
                mass = prod(moment(*args) for args in zip(widths, a, shift, m))
            if not mass:
                continue
            mass *= Q(perm(power, sum(m)), prod(map(factorial, m)))
            law = convolution(
                fixed_power(f0, power - sum(m)),
                fixed_power((-1, 1), sum((i + 1) * d for i, d in enumerate(m))),
            )
            for j, x in enumerate(law):
                out[j] += mass * x
        return tuple(out)

    base = integrated(n, uniform=True)
    assert sum(base) == 1 and min(base) > 0
    bump = integrated(n - k)
    for exact in (False, True):
        terms = {(0, 0, 1): 1, (1, 1, 0): -1}
        if exact:
            terms.update({(1, 0, 1): -Q(3, 2), (0, 1, 1): -1, (0, 0, 2): -Q(1, 4)})
        delta = [Q()] * len(base)
        affine = [Q()] * 3
        p = [Q()] * (3 * k + 1)
        for a, c in terms.items():
            polynomial = fixed_power(f0, k - sum(a))
            for v, degree in zip(V, a):
                polynomial = convolution(polynomial, fixed_power(v, degree))
            for j, value in enumerate(polynomial):
                p[j] += c * value
            for shift in indices(3, k - sum(a)):
                coefficient = c * Q(n, perm(n, sum(a) + sum(shift)))
                coefficient *= Q(
                    perm(k - sum(a), sum(shift)), prod(map(factorial, shift))
                )
                for j in range(3):
                    affine[j] += coefficient * prod(
                        moment(h, ai, li, int(i == j))
                        for i, (h, ai, li) in enumerate(zip(widths, a, shift))
                    )
                for j, value in enumerate(integrated(n, a, shift)):
                    delta[j] += coefficient * value
        assert affine == [0, 0, 1]
        assert sum(delta) == 0
        assert tuple(delta) == convolution(tuple(n * x for x in p), bump)
        assert (not any(delta)) == exact
        if not exact:
            derivatives = [
                sum(perm(j, t) * x for j, x in enumerate(p)) for t in range(5)
            ]
            assert derivatives == [0, 0, 0, 0, 36]
            assert sum(j**4 * x for j, x in enumerate(delta)) == n * derivatives[4]
            scaled = n**2 * sum(d * d / b for d, b in zip(delta, base))
            print(
                "adjoint n", n, "cells", len(base),
                "scaled squared norm", f"{float(scaled):.6f}",
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the exact checks.")
    ranks()
    for size in (4, 8, 12):
        adjoint(size)
