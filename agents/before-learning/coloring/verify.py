"""Exact small-graph checks and finite posterior-channel diagnostics."""

import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, log
from sys import version


def graph(bits):
    """Anchors 0..3, helpers 4..6, rows 7..9. Colors are named by the anchors."""
    edges = set(combinations(range(4), 2)) | set(combinations(range(4, 7), 2))
    for j, (mask, bit) in enumerate(zip((1, 2, 3), bits, strict=True)):
        edges.update((u, 7 + j) for u in range(4, 7))
        edges.update((u, 7 + j) for u in range(4) if (mask & u).bit_count() % 2 != bit)
    return edges


def optima(edges):
    """Minimum monochromatic count with at most four classes on every subset."""
    groups = 1 << 10
    inside = [
        sum(bool((s >> i) & (s >> j) & 1) for i, j in edges) for s in range(groups)
    ]

    @cache
    def best(s, k):
        if not s or k == 1:
            return inside[s]
        if s.bit_count() <= k:
            return 0
        anchor = s & -s
        group = s
        result = len(edges)
        while group and result:
            if group & anchor:
                result = min(result, inside[group] + best(s ^ group, k - 1))
            group = (group - 1) & s
        return result

    return [best(s, 4) for s in range(groups)]


def gadget():
    proper, far = [], []
    nbad = [0] * 11
    for bits in product((0, 1), repeat=3):
        parity = sum(bits) % 2
        (far if parity else proper).append(bits)
        edges = graph(bits)
        assert len(edges) == 24
        losses = optima(edges)
        assert losses[-1] == parity and not any(losses[:-1])
        for s, value in enumerate(losses):
            nbad[s.bit_count()] += int(value > 0)
    assert nbad[-1] == 4

    augmented_tv = []
    for size in range(11):
        pos, neg = Counter(), Counter()
        for pool, hist in ((proper, pos), (far, neg)):
            for rhs in pool:
                for vertices in combinations(range(10), size):
                    hist[vertices, tuple(rhs[i - 7] for i in vertices if i >= 7)] += 1
        tv = F((pos - neg).total(), pos.total())
        assert tv == F(comb(size, 3), comb(10, 3))
        augmented_tv.append(str(tv))
    return {
        "right_sides": len(proper) + len(far),
        "induced_optima": len(proper + far) * 2**10,
        "noncolorable_by_size": nbad,
        "tv_with_roles_and_lists": augmented_tv,
    }


def weight_rounding():
    """For each graph on four vertices minimize under a fixed mass constraint."""
    pairs = list(combinations(range(4), 2))
    weights = list(product(range(4), repeat=4))
    attempts = 0
    for flags in product((0, 1), repeat=len(pairs)):
        edges = [p for flag, p in zip(flags, pairs, strict=True) if flag]
        best, rounded = [999] * 13, [999] * 13
        for x in weights:
            val = sum(x[i] * x[j] for i, j in edges)
            r = sum(x)
            best[r] = min(best[r], val)
            if sum(v not in (0, 3) for v in x) <= 1:
                rounded[r] = min(rounded[r], val)
            attempts += 1
        assert best == rounded
    return attempts


def constants():
    A, alpha, ell, gamma = 10**7, 10**-7, 40, 0.001
    bad_row = alpha * A * (log(alpha) + ell * log(2) - 1)
    rank = gamma * (log((A + 1) / gamma) + 1 + ell * log(2))
    exposure = 6000 * gamma
    light = 0.75 - 0.001 + 0.001 * log(0.001 / 0.75)
    assert bad_row > 9 and rank < 0.25 and exposure > 5
    assert light > 0.73 and 2 * (0.73 * 100 - 1) > 100
    assert 200 / 0.01 * (alpha + 1e-8) < 0.25
    return {
        k: round(v, 8)
        for k, v in zip(
            ("row_tail", "rank_cost", "exposure_cost", "light_rate"),
            (bad_row, rank, exposure, light),
            strict=True,
        )
    }


# Four-state checks from the original resampling proof notes.
def information(joint):
    px = list(map(sum, joint))
    py = list(map(sum, zip(*joint)))
    assert sum(px) == sum(py) == 1
    return sum(
        float(cell) * log(float(cell / (p * q)))
        for p, row in zip(px, joint)
        for q, cell in zip(py, row)
        if cell
    )


def counts(b, p):
    return [comb(b, j) * p**j * (1 - p) ** (b - j) for j in range(b + 1)]


def independent_pair(A, B):
    return [[sum(4 * a * b for a, b in zip(x, y)) for y in zip(*B)] for x in zip(*A)]


def multiply(A, T):
    return [[sum(a * t for a, t in zip(row, col)) for col in zip(*T)] for row in A]


def condmean(A, Fx):
    return [
        sum(a * x for a, x in zip(col, Fx)) / sum(col) if sum(col) else 0
        for col in zip(*A)
    ]


def err(A, Fx):
    return sum(
        a * abs(x - h)
        for col, h in zip(zip(*A), condmean(A, Fx))
        for a, x in zip(col, Fx)
    )


def hat(z, j):
    u = F(1, 64**j)
    d = 63 * u if z > u else 63 * u / 64
    return z * max(0, 1 - abs(z - u) / d)


def check(P):
    b = [1, 2, 4, 8]
    Z = [[[p / 4 for p in counts(k, t)] for t in P] for k in b]
    G = [None] * 4 + [[[F(i == j, 4) for j in range(4)] for i in range(4)]]
    kt = [0] * 4
    budget = 0
    jsum = 0
    for t in reversed(range(4)):
        joint = independent_pair(G[t + 1], Z[t])
        channel = [
            [c / sum(row) for c in row] if sum(row) else [0] * len(row) for row in joint
        ]
        G[t] = multiply(G[t + 1], channel)
        assert list(map(sum, zip(*G[t]))) == list(map(sum, zip(*Z[t])))
        kt[t] = information(G[t])
    for t in range(4):
        new = information(independent_pair(G[t + 1], Z[t]))
        old = information(independent_pair(G[t - 1], Z[t])) if t else 0
        assert (
            -1e-12 <= new - old and kt[t] <= new - old + (kt[t - 1] if t else 0) + 1e-12
        )
        budget += kt[t] / b[t]
        jsum += (new - old) / b[t]
        for j in range(3):
            fx = [hat(min(p, 1 - p), j) for p in P]
            target = [hat(F(min(i, b[t] - i), b[t]), j) for i in range(b[t] + 1)]
            e = sum(
                w * abs(x - h) for x, row in zip(fx, Z[t]) for w, h in zip(row, target)
            )
            assert err(G[t], fx) <= 3 * err(G[t + 1], fx) + 2 * e
    assert budget <= 2 * jsum + 1e-12 and jsum <= 2 * information(Z[0]) + 1e-12


def two_blocks(p):
    signs = list(product((-1, 1), repeat=2))
    total_info = 0.0
    fresh = [[t / 4 for t in counts(1, x)] for x in p]
    for b in (1, 2, 4, 8):
        law = [[v / 4 for v in counts(b, x)] for x in p]
        pair = independent_pair(law, law)
        ib = information(pair)
        # Counts are sufficient in either block, and on the combined 2b observations.
        large = [[v / 4 for v in counts(2 * b, x)] for x in p]
        assert abs(ib - (2 * information(law) - information(large))) < 1e-12
        total_info += ib / b
        r2 = 0
        for slot in (0, 1):
            x = [s[slot] for s in signs]
            truth = [q if slot == 0 else min(q, 1 - q) for q in p]
            preds = [F(a if slot == 0 else min(a, b - a), b) for a in range(b + 1)]
            mean_a = condmean(law, x)
            mean_b = condmean(pair, mean_a)
            r2 += sum(q * r * r for q, r in zip(map(sum, pair), mean_b, strict=True))
            lhs = sum(s * y for s, y in zip(x, truth, strict=True)) / 4
            t0 = t1 = t2 = 0
            for s, y, row in zip(x, truth, law, strict=True):
                for i, mass in enumerate(row):
                    t0 += mass * (s - mean_a[i]) * (y - preds[i])
                    t2 += mass * mean_b[i] * y
                    # Under a fixed target the two blocks are independent.
                    cond_a = sum(q * a for q, a in zip(row, mean_a, strict=True)) * 4
                    t1 += mass * (cond_a - mean_b[i]) * (y - preds[i])
            assert lhs == t0 + t1 + t2
        assert float(r2) <= 2 * ib + 1e-12
    assert total_info <= 2 * information(fresh) + 1e-12


def resample():
    for P in product([F(0), F(1, 128), F(1, 3), F(1)], repeat=4):
        check(P)
        two_blocks(P)
    return {
        "laws": 4**4,
        "two_block_information": 4**5,
        "pairing_identities": 2 * 4**5,
        "information_transitions": 4**5,
        "L1": 3 * 4**5,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(
        json.dumps(
            {
                "python": version.split()[0],
                "gadget": gadget(),
                "posterior": resample(),
                "weight_vectors": weight_rounding(),
                "constants": constants(),
            },
            indent=2,
            sort_keys=True,
        )
    )
