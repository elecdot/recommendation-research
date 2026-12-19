"""Independent AI referee checks of the overlapping counts results.

Run in the root uv environment. All data are synthetic. No imports from
the paper's estimators, simulation, or likelihood implementations.
Keep the sizes small: exact enumeration grows exponentially.
"""

from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import combinations, permutations, product
from math import comb, exp, prod
from operator import or_

import numpy as np


def subsets(items):
    for length in range(1, len(items) + 1):
        yield from combinations(items, length)


def sign(x, target):
    """Atom x and item set target are bit masks."""
    if x & target != x:
        return 0
    return (-1) ** (target.bit_count() - x.bit_count())


def check_mobius():
    checked = 0
    for d in range(1, 5):
        atoms = range(1 << d)
        for target in atoms[1:]:
            scores = [sign(x, target) for x in atoms]
            assert sum(scores) == 0
            assert scores.count(1) == 2 ** (target.bit_count() - 1)
            for s in atoms[1:]:
                assert sum(scores[x] for x in atoms if x & s == s) == (target == s)
            # Evaluate the signed derivative identity on two integer grids.
            features = [s for s in atoms[1:] if s & target == s]
            for z in (
                {s: (2 * s + 3) % 7 - 3 for s in features},
                {s: 2 * s + 3 for s in features},
            ):
                left = sum(
                    scores[x] * prod(z[s] for s in features if x & s == s)
                    for x in atoms
                )
                right = sum(
                    prod(z[s] - 1 for s in cover)
                    for cover in subsets(features)
                    if reduce(or_, cover) == target
                )
                assert left == right
                checked += 1
    print("Möbius derivative point evaluations", checked)


def check_averaging():
    """Compare signed PGFs before and after averaging, in exact arithmetic."""
    # The groups form a 2 by 2 grid. Each pair uses a different coarsening.
    cells = {
        1: [0, 1, 2, 3], 2: [0, 1, 2, 3], 4: [0, 1, 2, 3],
        3: [0, 0, 1, 1], 6: [0, 1, 0, 1],
    }
    prob = [Fraction(x, 20) for x in [2, 1, 4, 1, 3, 4, 2, 3]]
    assert sum(prob) == 1
    z = {(s, g): 2 + (s * g + g + 3 * s) % 11 for s, col in cells.items() for g in col}

    def row_value(x, g):
        return prod(z[s, col[g]] for s, col in cells.items() if x & s == s)

    row = [sum(p * row_value(x, g) for x, p in enumerate(prob)) for g in range(4)]
    checked = 0
    for s, col in cells.items():
        length = 2 ** (s.bit_count() - 1)
        lists = [[x for x in range(8) if sign(x, s) == a] for a in [1, -1]]
        ps = [prod(prob[x] for x in seq) for seq in lists]
        # Each position has three states. Plus, minus, and the entire
        # complement. Include all its other contributions to the release.
        values = [[prod(row_value(x, g) for x in seq) for seq in lists] for g in range(4)]
        pgf = [[values[g][j] * ps[j] for j in range(2)] for g in range(4)]
        for g in range(4):
            pgf[g].append(row[g] ** length - sum(pgf[g]))
        mark = [1 / ps[0], -1 / ps[1], Fraction(0)]
        for anchor in range(4):
            donors = [g for g in range(4) if col[g] == col[anchor] for _ in range(2)]
            positions = [anchor, *donors]
            expected = (values[anchor][0] - values[anchor][1]) * prod(
                row[g] ** length for g in donors
            )
            obtained = Fraction(0)
            for state in product(range(3), repeat=len(positions)):
                if state[0] == 2:
                    continue
                avg = sum(mark[i] for i in state) / sum(i != 2 for i in state)
                mass = prod(pgf[g][j] for g, j in zip(positions, state, strict=True))
                obtained += avg * mass
                checked += 1
            assert obtained == expected
    print("eligible-anchor configurations by exact rational arithmetic", checked)


def check_crossing_fisher():
    """Enumerate 8**6 raw data sets and contract the seven scores by output."""
    cells = {
        1: [0, 0, 1, 1, 2, 2], 2: [0, 0, 1, 1, 2, 2], 4: [0, 0, 1, 1, 2, 2],
        3: [0, 0, 0, 0, 1, 1], 6: [0, 0, 1, 1, 1, 1],
    }
    prob = np.array([2, 1, 4, 1, 3, 4, 2, 3]) / 20
    raw = np.arange(8**6, dtype=np.int64)
    key = np.zeros_like(raw)
    val = np.ones_like(raw, dtype=float)
    step = 1
    for s, col in cells.items():
        for c in sorted(set(col)):
            for i, group in enumerate(col):
                if group == c:
                    key += ((raw // (8**i) % 8 & s) == s) * step
            step *= col.count(c) + 1
    _, index = np.unique(key, return_inverse=True)
    score = np.zeros((7, len(raw)))
    for i in range(6):
        x = raw // (8**i) % 8
        val *= prob[x]
        for target in range(1, 8):
            direction = np.array([sign(y, target) for y in range(8)])
            score[target - 1] += direction[x] / prob[x]
    mass = np.bincount(index, weights=val)
    deriv = np.array([np.bincount(index, weights=s * val) for s in score])
    assert abs(mass.sum() - 1) < 1e-12 and np.max(np.abs(deriv.sum(axis=1))) < 1e-10

    def weight(cover):
        return sum(
            prod((cells[s][i] == cells[s][j]) / cells[s].count(cells[s][i]) for s in cover)
            for i in range(6) for j in range(6)
        )

    weights = [
        max(weight(c) for c in subsets(cells) if reduce(or_, c) == target)
        for target in range(1, 8)
    ]
    scaled = (deriv / mass) @ deriv.T / np.sqrt(np.outer(weights, weights))
    eig = np.linalg.eigvalsh(scaled)
    assert eig.min() > 0
    print("crossed release outputs, weights, scaled Fisher eigenvalues", len(mass), weights, eig)


def profiles(d):
    return np.array(list(product((0, 1), repeat=d)), dtype=np.int64)


def check_singleton_parity():
    """Compare an exact orthogonal-series prediction to a direct convolution."""
    checked = 0
    for d, b in ((3, 6), (4, 5), (5, 4)):
        theta = Fraction(3, 5)
        # Every atom has integer weight 5 ± 3. In the null all weights are 5.
        rows = [
            (tuple(row), 5 + 3 * int(np.prod(2 * row - 1))) for row in profiles(d)
        ]
        pm = {(0,) * d: 1}
        for _ in range(b):
            nxt = defaultdict(int)
            for key, count in pm.items():
                for row, weight in rows:
                    y = tuple(i + int(j) for i, j in zip(key, row, strict=True))
                    nxt[y] += count * weight
            pm = nxt
        measured = Fraction(0)
        for y, mass in pm.items():
            null = 5**b * prod(comb(b, i) for i in y)
            measured += Fraction((mass - null) ** 2, null)
        measured /= (5 * 2**d) ** b
        predicted = sum(
            theta ** (2 * r) / (comb(b, r) ** (d - 2)) for r in range(1, b + 1)
        )
        assert measured == predicted
        checked += 1
    print("singleton parity chi-square identities by exact convolution", checked)


def check_log_moments(d, b):
    """Nonuniform laws with matched moments through d-1. Float64 convolution."""
    x = profiles(d)
    a, c, e = (2 * x - 1).T[:3]
    p = (19 + 2*a - 3*c + a*c + c*e - 2*a*e) / (19 * 2**d)
    delta = 3 / (19 * 2**d)
    q = p + delta * np.prod(2*x - 1, axis=1)
    assert p.min() > 0 and q.min() > 0
    mean = p @ x
    assert np.allclose(mean, q @ x)
    inv = np.linalg.inv(((x - mean).T * p) @ (x - mean))
    # Only the d! permutations of all distinct indices differ. Their
    # whitened norm squared divided by d! is delta² times a permanent.
    info = delta**2 * sum(
        prod(inv[i, j] for i, j in enumerate(order)) for order in permutations(range(d))
    )
    pm = np.ones((1,) * d)
    qm = pm.copy()
    for i in range(1, b + 1):
        pnew = np.zeros((i + 1,) * d)
        qnew = np.zeros_like(pnew)
        for row, p0, q0 in zip(x, p, q, strict=True):
            t = tuple(slice(j, j + i) for j in row)
            pnew[t] += pm * p0
            qnew[t] += qm * q0
        pm, qm = pnew, qnew
    assert np.isclose(pm.sum(), 1) and np.isclose(qm.sum(), 1)
    ll = np.log(qm / pm)
    kl = -np.sum(pm * ll)
    var = np.sum(pm * (ll + kl) ** 2)
    h2 = np.sum((np.sqrt(pm) - np.sqrt(qm)) ** 2)
    ratios = np.array([2 * kl, var, 4 * h2]) / (info * b ** (2 - d))
    print(f"k={d} b={b} J={info:.10f}, normalized 2KL, var, 4H²", ratios)


def check_parity(d=5, max_n=8):
    """Exact integer enumeration of the Gram matrix under both clean laws."""
    x = profiles(d)
    features = np.column_stack([x, *[x[:, i] * x[:, j] for i, j in combinations(range(d), 2)]])
    base = max_n + 1
    encoded = [sum(int(y) * base**i for i, y in enumerate(row)) for row in features]
    rows = [
        [code for code, row in zip(encoded, x, strict=True) if row.sum() % 2 == s]
        for s in range(2)
    ]
    laws = [{0: 1}, {0: 1}]
    for n in range(1, max_n + 1):
        for s in range(2):
            nxt = defaultdict(int)
            for t, mass in laws[s].items():
                for r in rows[s]:
                    nxt[t + r] += mass
            laws[s] = nxt
            assert sum(nxt.values()) == len(rows[s]) ** n
        common = laws[0].keys() & laws[1].keys()
        assert bool(common) == (n % 4 == 0)
        for t in common:
            y = [(t // base**i) % base for i in range(features.shape[1])]
            u, v = y[:d], y[d:]
            assert all(j % 2 == 0 for j in u)
            assert (sum(u) - 2 * sum(v)) % 8 == 0
            assert (sum(u) + 2 * sum(v) - n) % 8 == 0
        overlap = sum(min(laws[0][r], laws[1][r]) for r in common)
        error = Fraction(overlap, 2 * len(rows[0]) ** n)
        print("boundary d, n, even outputs, intersection, error", d, n, len(laws[0]), len(common), error)


def residue_law(d, n, s, lam):
    """Limit experiment via the XOR of defects and one extra parity bit.

    Here s is the parity of the clean rows. The count of defects has
    mean lam <= 4. Truncation at 60 has missing mass below 1e-47.
    """
    assert 0 <= lam <= 4
    support = [[x for x in range(1 << d) if x.bit_count() % 2 == t] for t in range(2)]
    defects = {(0, 0): 1.0}
    out = defaultdict(float)
    prob = exp(-lam)
    for r in range(61):
        for (mask, bit), weight in defects.items():
            for fair in range(2):
                if s == 0:
                    for b in support[0]:
                        out[mask, b, (r + 4*bit) % 8, (r + 4*fair) % 8] += prob * weight / 2**d
                else:
                    for a in support[(n-r) % 2]:
                        out[a, mask, (n-r + 4*fair) % 8, (n-r + 4*bit) % 8] += prob * weight / 2**d
        prob *= lam / (r + 1)
        if not prob:
            break
        nxt = defaultdict(float)
        for (mask, bit), weight in defects.items():
            for x in support[1-s]:
                nxt[mask ^ x, bit ^ ((x.bit_count() // 2) % 2)] += weight / 2**(d-1)
        defects = nxt
    assert abs(sum(out.values()) - 1) < 1e-12
    return out


def check_defects():
    d = 5
    for lam in (0, 0.25, 1, 4):
        errors = []
        p = residue_law(d, 0, 0, lam)
        for n in range(8):
            q = residue_law(d, n, 1, lam)
            error = sum(min(p[y], q.get(y, 0.0)) for y in p) / 2
            if lam == 0:
                assert error == (2**(-d-1) if n % 4 == 0 else 0)
            else:
                assert len(p) == len(q) == 2 ** (2*d + 2)
                assert 0 < error < 0.5
            errors.append(error)
        np.testing.assert_allclose(errors[:4], errors[4:], atol=1e-13, rtol=0)
        print(f"limit d={d} lambda={lam} errors by n mod 4", np.array(errors[:4]))


if __name__ == "__main__":
    check_mobius()
    check_averaging()
    check_crossing_fisher()
    check_singleton_parity()
    for k, size in ((3, 64), (4, 24), (5, 12)):
        check_log_moments(k, size)
    check_parity()
    check_defects()
