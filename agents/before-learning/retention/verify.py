"""Exact small examples and comparisons of the retained-weight scores."""

from __future__ import annotations

import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import prod, sqrt


def average(p, f):
    return sum(
        prod(u if bit else 1 - u for u, bit in zip(p, bits, strict=True))
        * f(tuple(bit / u for u, bit in zip(p, bits, strict=True)))
        for bits in product((0, 1), repeat=len(p))
    )


def adaptive(floors, score):
    """Best adaptive expectation across arbitrary next names and three rates."""

    @cache
    def rec(w):
        if None not in w:
            return score(w)
        return max(
            p * rec(w[:i] + (1 / p,) + w[i + 1 :])
            + (1 - p) * rec(w[:i] + (Q(0),) + w[i + 1 :])
            for i, f in enumerate(floors)
            if w[i] is None
            for p in (f, (1 + f) / 2, Q(1))
        )

    v = rec((None,) * len(floors))
    assert v == average(floors, score)
    return v, rec.cache_info().currsize


def policies(n):
    return list(product((-1, 1), repeat=n))


def curves():
    p = [Q(1, 3), Q(1, 2), Q(1, 4)]
    cases = []
    for j in range(8):
        vertices = policies(3)

        def payoff(w, x, j=j):
            return sum(((i + j) % 3 - 1) * w[i] * x[i] for i in range(3)) + sum(
                (-1) ** (j >> (i + k - 1) & 1) * (1 + i + k) * w[i] * w[k] * x[i] * x[k]
                for i, k in combinations(range(3), 2)
            )

        def optimum(w, payoff=payoff, vertices=vertices):
            return max(payoff(w, x) for x in vertices)

        full = optimum([1] * 3)
        expected, states = adaptive(p, optimum)
        assert expected >= full
        cases.append([j, str(full), str(expected), states])
        for x in vertices:
            assert average(p, lambda w, x=x, payoff=payoff: payoff(w, x)) == payoff(
                [1] * 3, x
            )
    return cases


def check_cycles():
    out = {}
    for l in range(3, 8):
        p = Q(2, 5)

        def optimum(w, l=l):
            # Positive along a path and negative on its closing edge.
            return max(
                sum(w[i] * w[i + 1] * y[i] * y[i + 1] for i in range(l - 1))
                - w[-1] * w[0] * y[-1] * y[0]
                for y in policies(l)
            )

        pos = average([p] * l, optimum) - optimum([1] * l)
        assert pos == 2 * (1 - p ** (l - 2))
        out[l] = str(pos)
    return out


def pair_profile():
    vals = []
    grid = [Q(1, 64), Q(1, 5), Q(2, 3), Q(1)]
    weights = [[0, 1, 2, 0], [1, 0, 4, 2], [2, 4, 0, 3], [0, 2, 3, 0]]
    # Multiply the optimum by 2 sqrt(2) to get a rational expression.
    # The Euclidean norms in the profile are compared in floating point.
    for pi in product(grid, repeat=4):

        def score(w):
            return sum(
                w[i] * abs(sum(weights[i][j] * (w[j] - 1) for j in range(4)))
                for i in range(4)
            )

        gain = average(pi, score)
        profile = bound = 0.0
        for row in weights:
            scale = average(
                pi,
                lambda w, row=row: sqrt(
                    sum((a * (u - 1)) ** 2 for a, u in zip(row, w, strict=True))
                ),
            )
            s = [2 * p * (1 - p) for p in pi]
            c = [a / p for a, p in zip(row, pi, strict=True)]
            fits = {}
            for mask in product((0, 1), repeat=4):
                linear = sum(s[i] * c[i] for i in range(4) if mask[i])
                quad = sum(s[i] * c[i] ** 2 for i in range(4) if not mask[i])
                fits[mask] = float(linear) + sqrt(quad)
            h = min(fits.values())
            ordered = sorted(range(4), key=c.__getitem__, reverse=True)
            assert (
                abs(
                    h
                    - min(
                        fits[tuple(int(i in ordered[:k]) for i in range(4))]
                        for k in range(5)
                    )
                )
                < 1e-11
            )
            assert scale - 1e-11 <= h <= 4 * scale + 1e-11
            profile += scale
            bound += h
        assert float(gain) + 1e-11 >= profile / (2 * sqrt(2))
        if profile > 0:
            vals.append([float(gain) / (2 * sqrt(2) * profile), bound / profile])
    return {
        "designs": len(grid) ** 4,
        "nonzero": len(vals),
        "min_simultaneous_fraction": round(min(x[0] for x in vals), 9),
        "max_computable_over_profile": round(max(x[1] for x in vals), 9),
    }


def calibrated():
    marg = corrected = Q(0)
    for x, y in product(range(2), repeat=2):
        q = Q(1 + 2 * x, 4)
        prob = (q if y else 1 - q) / 2
        marg += prob * 4 * x * y
        corrected += prob * 2 * x * y / q
    assert (marg, corrected) == (Q(3, 2), Q(1))

    def distance(t):
        return abs(abs(2 * t - 1) - Q(3, 4))

    end = (7 * distance(0) + distance(1)) / 8
    mixed = (3 * distance(0) + distance(Q(1, 2))) / 4
    assert end == Q(1, 4) and mixed == Q(3, 8)
    optima = []
    for mode in (1, 0, -1):
        gain = Q(0)
        for x, y in product(range(2), repeat=2):
            q = (2 + mode * (2 * x - 1)) * Q(1, 4)
            prob = (q if y else 1 - q) / 2
            gain += prob * abs(2 * x * (y / q - 1))
        optima.append(gain)
    assert optima == [Q(1, 2), Q(1), Q(3, 2)]
    return {
        "fixed": list(map(str, (marg, corrected))),
        "optimized": list(map(str, optima)),
        "image_distance": list(map(str, (end, mixed))),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(
        json.dumps(
            {
                "adaptive": curves(),
                "misweighting_and_distance": calibrated(),
                "cycles": check_cycles(),
                "pair_profiles": pair_profile(),
            },
            indent=2,
        )
    )
