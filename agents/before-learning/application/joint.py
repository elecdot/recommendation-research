"""Post hoc aggregate bounds with a shared, unknown subset of mutual matches.

Optimize prices only. No graph of later encounters is reported or retained.
The code makes no attempt to identify a person or to infer an individual edge.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product

import numpy as np
from scipy.optimize import linprog

import referee


def max_value(matrix, low, high, weight):
    """LP dual for the box with lower/upper constraints on row sums."""
    if not weight.size:
        return 0.0 if max(low, default=0) == 0 else None
    rhs = np.r_[high, -low, np.ones(len(weight))]
    dual = np.c_[-matrix.T, matrix.T, -np.eye(len(weight))]
    sol = linprog(
        rhs,
        A_ub=dual,
        b_ub=-weight,
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if sol.status == 3:
        return None
    if not sol.success:
        raise ArithmeticError(sol.message)
    assert np.max(dual @ sol.x + weight) < 1e-7
    return sol.fun


def allowed(raw, degree, zero_is_no):
    answer, amount = raw
    try:
        k = Fraction(amount) if amount else None
    except (ValueError, ZeroDivisionError):
        k = -1
    if answer == "1" and degree:
        if k is None:
            return 1, degree
        if 1 <= k <= degree and int(k) == k:
            return int(k), int(k)
    if (answer == "2" or (zero_is_no and answer == "0")) and k in (0, None):
        return 0, 0
    return 0, degree


def build(event):
    people = sorted({a for a, _ in event})
    idx = {u: i for i, u in enumerate(people)}
    edges = [(u, v) for (u, v), b in event.items() if u < v and b and event[v, u]]
    mtx = np.zeros((len(people), len(edges)))
    sides = {}
    # Check the two parts using only the existing encounter roster.
    for seed in people:
        if seed in sides:
            continue
        todo = [seed]
        sides[seed] = 1
        for u in todo:
            for v in people:
                if (u, v) not in event:
                    continue
                if v not in sides:
                    sides[v] = -sides[u]
                    todo.append(v)
                assert sides[v] != sides[u]

    coefs = defaultdict(lambda: np.zeros(2))
    for u in people:
        items, f = referee.problem(event, u)
        assert len(items) >= 2
        plans, _, _ = referee.choose(f, verify=False)
        x = np.array([event[u, v] for v in items])
        for r, (a, b) in enumerate(referee.PRIMARY.values()):
            q = (np.asarray(plans[a]) - plans[b])[x, np.arange(len(items))].sum(axis=0)
            for v, c in zip(items, q, strict=True):
                coefs[u, v][r] = c
    scores = np.zeros((2, len(edges)))
    for i, (u, v) in enumerate(edges):
        mtx[idx[u], i] = mtx[idx[v], i] = 1
        scores[:, i] = coefs[u, v] + coefs[v, u]
    return people, mtx, scores


def main():
    assert sha256((referee.DATA / "columbia-key.doc").read_bytes()).hexdigest() == (
        "bd8a332159f4eee9e32ab3ab841801863b98e9b75196a40fa64d288d4bfc056e"
    )
    groups, _, cards, _ = referee.columbia()
    info = defaultdict(set)
    incomplete = set()
    waves = set().union(*groups)
    for row in referee.records("columbia"):
        g = int(row["wave"])
        if g in waves:
            info[g, row["iid"]].add((row["date_3"], row["numdat_3"]))
            if not row["pid"]:
                incomplete.add(g)
    assert len(info) == 474 and all(len(a) == 1 for a in info.values())
    results = defaultdict(list)
    bad = Counter()
    for night in groups:
        total = 0
        values = defaultdict(lambda: np.zeros((2, 2)))
        full = np.zeros(2)
        for g in night:
            people, m, w = build(cards[g])
            total += len(people)
            full += w.sum(axis=1)
            d = m.sum(axis=1).astype(int)
            for model in ("all", "documented", "zero_as_no"):
                bounds = [
                    (0, di)
                    if g in incomplete or model == "all"
                    else allowed(next(iter(info[g, u])), di, model == "zero_as_no")
                    for u, di in zip(people, d, strict=True)
                ]
                lo, hi = np.array(bounds).T
                if max_value(m, lo, hi, np.zeros(m.shape[1])) is None:
                    bad[model] += 1
                    continue
                for i, score in enumerate(w):
                    high = max_value(m, lo, hi, score)
                    low = -max_value(m, lo, hi, -score)
                    assert low <= high + 1e-7
                    values[model][i] += np.array([low, high])
        results["all_declared_mutual"].append(full / total)
        for name, x in values.items():
            results[name].append(x / total)
    assert len(results["all_declared_mutual"]) == 12
    for name in ("all_declared_mutual", "all", "documented", "zero_as_no"):
        if bad[name]:
            print(name, "infeasible waves", bad[name], "out of", len(waves))
        else:
            assert len(results[name]) == len(groups)
            print(name, "mean", np.mean(results[name], axis=0).round(10).tolist())


def brute():
    """Compare the price program with full enumeration on synthetic 2x2 blocks."""
    sides = [(0, 2), (0, 3), (1, 2), (1, 3)]
    a = np.zeros((4, 4), dtype=int)
    for j, (x, y) in enumerate(sides):
        a[x, j] = a[y, j] = 1
    feasible = np.array(list(product((0, 1), repeat=4)))
    deg = feasible @ a.T
    weights = np.array([-1, 2, 7, -4])
    for x in product(((0, 0), (0, 2), (1, 1), (1, 2)), repeat=4):
        lo, hi = np.array(x).T
        keep = ((deg >= lo) & (deg <= hi)).all(axis=1)
        claimed = max_value(a, lo, hi, weights)
        if not keep.any():
            assert claimed is None
        else:
            assert abs(claimed - np.max(feasible[keep] @ weights)) < 1e-8


if __name__ == "__main__":
    brute()
    main()
