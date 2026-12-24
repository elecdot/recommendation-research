"""Exact worst ambiguity, by rational alternating interpolation.

All laws in this program are item-exchangeable and have 1..n-1 yes
answers.  The optimization target is Phi itself.  See finite.tex for the
primal and dual argument.  No random numbers or external data are used.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, prod
from typing import NamedTuple


def choose(n: int, k: int) -> int:
    return comb(n, k) if 0 <= k <= n else 0


def absolute_count(a: int, z: int) -> int:
    """Unnormalized absolute imbalance of z yes answers on two a-sets."""
    return 2 * a * choose(a - 1, z // 2) * choose(a - 1, z - 1 - z // 2)


@cache
def value(n: int, s: int) -> Q:
    """Phi for a uniform permutation of exactly s yes answers."""
    a = (n - 1) // 2
    left = n - 2 * a
    total = sum(comb(left, j) * absolute_count(a, s - j) for j in range(left + 1))
    return Q(total, (n - 1) * comb(n, s))


class Certificate(NamedTuple):
    ratio: Q
    high: dict[int, Q]
    low: dict[int, Q]
    nodes: tuple[int, ...]
    exchanges: int


def node(n: int, s: int) -> int:
    return s * (n - s)


def alternant(n: int, support: tuple[int, ...]) -> tuple[dict[int, Q], Q]:
    """Signed mass annihilating powers through len(support)-2 and error."""
    z = {s: node(n, s) for s in support}
    weight = {s: Q(1, prod(z[s] - z[t] for t in support if t != s)) for s in support}
    numerator = sum(weight[s] * value(n, s) for s in support)
    if numerator < 0:
        weight = {s: -w for s, w in weight.items()}
    denominator = sum(abs(weight[s]) * value(n, s) for s in support)
    return weight, abs(numerator) / denominator


def interpolant(n: int, points: dict[int, Q]) -> list[Q]:
    """Coefficients in Newton order, using node(n,s) for each abscissa."""
    z = [node(n, s) for s in points]
    b = list(points.values())
    for r in range(1, len(z)):
        for i in range(len(z) - 1, r - 1, -1):
            b[i] = (b[i] - b[i - 1]) / (z[i] - z[i - r])
    return b


def evaluate(n: int, indices: tuple[int, ...], b: list[Q], s: int) -> Q:
    x = node(n, s)
    y = b[-1]
    for j in range(len(b) - 2, -1, -1):
        y = y * (x - node(n, indices[j])) + b[j]
    return y


def certificate(n: int, k: int) -> Certificate:
    """Simultaneous witnesses and an exhaustive dual check on all counts."""
    if n < 3 or not 0 <= k <= n:
        raise ValueError("Require n >= 3 and 0 <= k <= n")
    h, degree = n // 2, k // 2
    if degree >= h - 1:
        # The folded count law is identified by Vandermonde interpolation.
        return Certificate(Q(1), {1: Q(1)}, {1: Q(1)}, tuple(range(1, h + 1)), 0)
    nodes = tuple(1 + (h - 1) * i // (degree + 1) for i in range(degree + 2))
    exchanges, last = 0, Q(-1)
    while True:
        w, eps = alternant(n, nodes)
        assert last < eps < 1
        signs = {s: 1 if w[s] > 0 else -1 for s in nodes}
        points = {s: value(n, s) * (1 - signs[s] * eps) for s in nodes[:-1]}
        b = interpolant(n, points)
        worst = Q(-1)
        for s in range(1, h + 1):
            err = 1 - evaluate(n, nodes, b, s) / value(n, s)
            if s in signs:
                assert err == signs[s] * eps
            if abs(err) > worst:
                worst, peak, direction = abs(err), s, 1 if err > 0 else -1
        if worst <= eps:
            mass = sum(v for v in w.values() if v > 0)
            high = {s: v / mass for s, v in w.items() if v > 0}
            low = {s: -v / mass for s, v in w.items() if v < 0}
            ratio = (1 + eps) / (1 - eps)
            cert = Certificate(ratio, high, low, nodes, exchanges)
            check(n, k, cert)
            return cert
        # Exchange one node, keeping the old error signs alternating.
        j = sum(s < peak for s in nodes)
        if j and signs[nodes[j - 1]] == direction:
            drop = nodes[j - 1]
        elif j < len(nodes) and signs[nodes[j]] == direction:
            drop = nodes[j]
        else:
            assert j in (0, len(nodes))
            drop = nodes[-1] if j == 0 else nodes[0]
        nodes = tuple(sorted((set(nodes) - {drop}) | {peak}))
        exchanges += 1
        last = eps


def depth_law(n: int, k: int, measure: dict[int, Q]) -> tuple[Q, ...]:
    """Distribution of yes counts after a k-draw, reflecting every row."""
    return tuple(
        sum(
            mass * sum(choose(v, j) * choose(n - v, k - j) for v in (s, n - s))
            for s, mass in measure.items()
        )
        / (2 * comb(n, k))
        for j in range(k + 1)
    )


def check(n: int, k: int, cert: Certificate) -> None:
    """Verify both lower and upper certificates from the two sparse laws."""
    for law in (cert.high, cert.low):
        assert all(1 <= s <= n // 2 and mass > 0 for s, mass in law.items())
        assert sum(law.values()) == 1
    assert depth_law(n, k, cert.high) == depth_law(n, k, cert.low)

    def objective(law: dict[int, Q]) -> Q:
        return sum(value(n, s) * mass for s, mass in law.items())

    assert cert.ratio == objective(cert.high) / objective(cert.low)
    if k // 2 >= n // 2 - 1:
        assert cert.ratio == 1
        return
    points = {s: value(n, s) for s in cert.high}
    points.update({s: value(n, s) * cert.ratio for s in cert.low})
    assert len(points) == k // 2 + 2
    b = interpolant(n, points)
    assert b[-1] == 0
    for s in range(1, n // 2 + 1):
        approx = evaluate(n, tuple(points), b, s)
        assert value(n, s) <= approx <= cert.ratio * value(n, s)


def direct_checks() -> dict:
    counts = contrasts = grids = 0
    for n in range(3, 21):
        a = (n - 1) // 2
        for s in range(1, n):
            numerator = sum(
                abs(u - v) * comb(a, u) * comb(a, v) * choose(n - 2 * a, s - u - v)
                for u in range(a + 1)
                for v in range(a + 1)
            )
            assert value(n, s) == Q(numerator, (n - 1) * comb(n, s))
            counts += 1
        for k in range(n + 1):
            result = certificate(n, k)
            check(n, k, result)
            contrasts += 1
            # Independent enumeration of the best ratio for small cases.
            extreme = Q(1)
            for support in combinations(range(1, n // 2 + 1), k // 2 + 2):
                _, e = alternant(n, support)
                extreme = max(extreme, (1 + e) / (1 - e))
                grids += 1
            assert extreme == result.ratio
    return {"direct_counts": counts, "contrasts": contrasts, "alternants": grids}


def example(n: int, k: int, full: bool) -> dict:
    cert = certificate(n, k)
    row = {
        "n": n,
        "k": k,
        "ratio_decimal": round(float(cert.ratio), 9),
        "exchanges": cert.exchanges,
        "nodes": list(cert.nodes),
    }
    if full:
        row.update(
            ratio=str(cert.ratio),
            high={str(s): str(mass) for s, mass in cert.high.items()},
            low={str(s): str(mass) for s, mass in cert.low.items()},
            observed=[str(x) for x in depth_law(n, k, cert.high)],
        )
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", nargs=2, type=int, metavar=("N", "K"))
    opts = parser.parse_args()
    if opts.instance:
        output = example(*opts.instance, full=True)
    else:
        output = {
            "checks": direct_checks(),
            "examples": [
                example(n, k, full=(n == 31 and k in (2, 6)))
                for n in (31, 64, 255, 1024)
                for k in (1, 2, 4, 6, 8, 12, 16, 24, 32)
                if k <= n
            ],
        }
    print(json.dumps(output, indent=2))
