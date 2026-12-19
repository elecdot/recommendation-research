"""Independent b=8 review. No per-group, policy or witness output."""

import csv
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isclose, lcm
import os
from statistics import mean, stdev

import numpy as np

from verify_maps import CELLS, FILES, HERE, HITS, INPUT, histograms, possible


def reduce_file(rows):
    """Use exact row enumeration and count hits directly for every candidate."""
    base = np.zeros((180, 8), dtype=np.int64)
    changes = []
    for group in np.array_split(rows, len(rows) // 8):
        table = np.bincount(CELLS[group].ravel(), minlength=180)
        choices = list(histograms(table.tolist(), len(group)))
        assert choices
        counts = HITS[np.array(choices)].sum(axis=1)
        base += counts[-1]
        if len(choices) > 1:
            changes.append(counts - counts[-1])

    # advantage[c,i,j] is the largest score of i minus that of j.
    advantage = base[:, :, None] - base[:, None, :]
    for h in changes:
        advantage += (h[:, :, :, None] - h[:, :, None, :]).max(axis=0)
    unknown = np.flatnonzero((advantage.max(axis=1) > 0).all(axis=1))
    assert 0 < len(unknown) <= 11
    contenders = []
    for scores in advantage[unknown]:
        keep = np.flatnonzero((scores >= 0).all(axis=1))
        assert len(keep) == 2
        # Every other action loses strictly to a fixed surviving action.
        assert ((scores[:, keep].min(axis=1) < 0).sum() == 6)
        contenders.append(keep)
    first, second = np.array(contenders).T

    def difference(h):
        return h[..., unknown, second] - h[..., unknown, first]

    start = difference(base)
    blocks = [d for h in changes if (d := difference(h)).any()]
    options = np.zeros((len(blocks), max(map(len, blocks)), len(start)), dtype=np.int64)
    for i, block in enumerate(blocks):
        options[i, :len(block)] = block  # zero is always an option
    return start, options


def strict_maps(start, options, actions):
    """Prove every attainable partial sign pattern extends to a strict one."""
    def feasible(signs):
        return possible(start * signs - abs(signs), options * signs)

    dim = len(start)
    full = np.array([a for a in actions if feasible(2 * a - 1)])
    assert len(full)
    # Ternary digits in order wildcard, negative, positive. Propagate
    # existence of an extension along each axis by a Boolean union.
    extension = np.zeros([3] * dim, dtype=bool)
    extension[tuple((full + 1).T)] = True
    for axis in range(dim):
        view = extension.swapaxes(0, axis)
        view[0] = view[1] | view[2]
    minimal = ~extension
    for axis in range(dim):
        view = minimal.swapaxes(0, axis)
        view[1:] &= extension.swapaxes(0, axis)[0]
    blockers = np.argwhere(minimal)
    for digits in blockers:
        assert not feasible(np.array([0, -1, 1])[digits])
    return full, len(blockers)


def positive(row):
    return sum(max(x, 0) for x in row)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def simplex(files, bound):
    """Exact finite-game LP. The tableau is scaled by a common denominator.

    Maximize t subject to 0 <= p <= 1 and t - d.p <= bound - sum(d+)
    for each known file d. The initial slack basis is feasible.
    """
    dim = len(files[0])
    n = dim + 1
    tab = [[int(i == j) for j in range(dim)] + [0, 1] for i in range(dim)]
    tab.extend([*[-x for x in d], 1, bound - positive(d)] for d in files)
    basis = list(range(n, n + len(tab)))
    outside = list(range(n))
    tab.append([0] * dim + [-1, 0])
    scale = 1
    while True:
        # Bland's rule, including the ratio tie.
        enter = [j for j in range(n) if tab[-1][j] < 0]
        if not enter:
            break
        j = min(enter, key=outside.__getitem__)
        leave = [i for i in range(len(basis)) if tab[i][j] > 0]
        i = min(leave, key=lambda k: (Fraction(tab[k][-1], tab[k][j]), basis[k]))
        pivot = tab[i][j]
        for k, row in enumerate(tab):
            if k == i:
                continue
            coeff = row[j]
            for col in range(n + 1):
                top = pivot * row[col] - coeff * tab[i][col]
                row[col], remainder = divmod(top, scale)
                assert not remainder
            row[j] = -coeff
            assert row[-1] >= 0
        tab[i][j] = scale
        scale = pivot
        basis[i], outside[j] = outside[j], basis[i]

    primal = dict(zip(basis, [row[-1] for row in tab[:-1]], strict=True))
    dual = dict(zip(outside, tab[-1][:-1], strict=True))
    p = [primal.get(i, 0) for i in range(dim)]
    weights = [dual.get(n + dim + i, 0) for i in range(len(files))]
    assert all(0 <= x <= scale for x in p)
    assert min(weights) >= 0 and sum(weights) == scale
    value = bound * scale - tab[-1][-1]
    # Certify directly from the two strategies, independently of pivots.
    upper = max(scale * positive(d) - dot(d, p) for d in files)
    lower = dot(weights, map(positive, files)) - positive(
        dot(weights, column) for column in zip(*files, strict=True)
    )
    assert lower == upper == value
    return p, scale, value


def solve(start, options):
    actions = np.array(list(product((0, 1), repeat=len(start))), dtype=np.int64)
    winners, blockers = strict_maps(start, options, actions)
    a = -start - options.min(axis=1).sum(axis=0)
    b = start + options.max(axis=1).sum(axis=0)
    assert (a > 0).all() and (b > 0).all()
    bound = int(b.sum()) + 1
    magnitude = int((abs(start) + abs(options).max(axis=1).sum(axis=0)).sum())

    def worst(p, denominator):
        """Maximize simultaneously over the verified codebook and the file."""
        dtype = np.int64 if 4 * magnitude * denominator < 2**63 else object
        directions = winners.astype(dtype) * denominator - np.asarray(p, dtype=dtype)
        contribution = options @ directions.T
        values = start @ directions.T + contribution.max(axis=1).sum(axis=0)
        top = int(values.argmax())
        selected = contribution[:, :, top].argmax(axis=1)
        d = (start + options[np.arange(len(options)), selected].sum(axis=0)).tolist()
        score = int(values[top])
        assert score == denominator * positive(d) - dot(d, list(map(int, p)))
        return score, d

    lo, hi = a.tolist(), b.tolist()
    pure = [int(u > v) for v, u in zip(lo, hi, strict=True)]
    prob = [Fraction(u, v + u) for v, u in zip(lo, hi, strict=True)]
    scale = lcm(*(p.denominator for p in prob))
    mixed = [int(p * scale) for p in prob]
    pure_actual, first = worst(pure, 1)
    mixed_actual, second = worst(mixed, scale)
    files = list(dict.fromkeys(map(tuple, [start.tolist(), first, second])))
    while True:
        p, z, lower = simplex(files, bound)
        upper, d = worst(p, z)
        if upper == lower:
            break
        assert upper > lower and tuple(d) not in files
        files.append(tuple(d))
    randomized = Fraction(upper, z)

    # Every deterministic policy is allowed, including those that never
    # occur as a complete optimum. Add counterexamples until the best
    # lower bound is attained on the entire uncertainty set.
    while True:
        loss = [positive(d) - actions @ np.array(d) for d in files]
        lower = np.max(loss, axis=0)
        p = actions[lower.argmin()]
        det, d = worst(p, 1)
        if det == lower.min():
            break
        assert det > lower.min() and tuple(d) not in files
        files.append(tuple(d))

    actual = Fraction(mixed_actual, scale)
    allowed = [(0, 1) if x == y else (int(x < y),) for x, y in zip(lo, hi, strict=True)]
    best_ties = min(worst(action, 1)[0] for action in product(*allowed))
    assert randomized <= det <= best_ties <= pure_actual and randomized <= actual
    return dict(
        dim=len(start), blockers=blockers, messages=len(winners),
        bits=(len(winners) - 1).bit_length(), deterministic=det, randomized=randomized,
        cell_det_bound=sum(min(x, y) for x, y in zip(lo, hi, strict=True)),
        cell_det_shared=pure_actual, cell_det_best_ties=best_ties,
        cell_rand_bound=dot(lo, prob), cell_rand_shared=actual,
        gain_vs_cell_det=pure_actual - det, gain_vs_cell_rand=actual - randomized,
        gain_vs_deterministic=det - randomized,
    )


def read(name):
    with (HERE / name).open(newline="") as fp:
        records = list(csv.DictReader(fp))
    assert len(records) == 64 and all(row["nominal"] == "8" for row in records)
    return {(int(r["volume"]), int(r["rep"])): r for r in records}


def check(values, requests, weak, loss):
    assert int(weak["unresolved_cells"]) == int(loss["unresolved_cells"]) == values["dim"]
    for field in ("strict_patterns", "maximal_patterns", "messages"):
        assert int(weak[field]) == values["messages"]
    assert int(weak["bits"]) == values["bits"]
    assert int(loss["requests"]) == requests
    assert values["deterministic"] == int(loss["deterministic_hits"])
    result = values["randomized"]
    assert result == Fraction(int(loss["random_hits_num"]), int(loss["random_hits_den"]))
    lo, hi = (int(loss[f"random_{side}_numerator"]) for side in ("lower", "upper"))
    assert lo <= result * 10**12 <= hi
    assert isclose((hi - lo) / (requests * 10**12), float(loss["gap"]), rel_tol=1e-11)
    for key in METRICS:
        assert isclose(float(values[key] / requests), float(loss[key]), rel_tol=1e-11), key


METRICS = ("deterministic", "randomized", "cell_det_bound", "cell_det_shared",
           "cell_det_best_ties", "cell_rand_bound", "cell_rand_shared",
           "gain_vs_cell_det", "gain_vs_cell_rand", "gain_vs_deterministic")


def summaries(volume, results, total):
    for name, keys in (("minimax-summary.csv", METRICS),
                       ("exact-map-weak-summary.csv", ("bits", "messages", "strict_patterns",
                                                      "maximal_patterns", "unresolved_cells"))):
        with (HERE / name).open(newline="") as fp:
            table = {r["field"]: r for r in csv.DictReader(fp) if int(r["volume"]) == volume}
        for key in keys:
            field = {"strict_patterns": "messages", "maximal_patterns": "messages",
                     "unresolved_cells": "dim"}.get(key, key)
            scale = total if key in METRICS else 1
            values = [float(r[field] / scale) for r in results]
            assert int(table[key]["reps"]) == len(values) == 32
            measures = dict(minimum=min(values), maximum=max(values), mean=mean(values),
                            se=stdev(values) / len(values)**0.5)
            for label, value in measures.items():
                assert isclose(value, float(table[key][label]), rel_tol=1e-11), (key, label)


def verify():
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    all_rows = {}
    for volume, (n, digest) in FILES.items():
        path = INPUT / f"jester-{volume}.npy"
        assert sha256(path.read_bytes()).hexdigest() == digest
        scores = np.load(path, allow_pickle=False)
        assert scores.shape == (n, 10)
        all_rows[volume] = (scores > 0) @ (1 << np.arange(9, -1, -1))
    out = {2: [], 3: []}
    for rep in range(32):
        for volume, rows in all_rows.items():
            rng = np.random.default_rng([401598, volume, 8, rep])
            values = solve(*reduce_file(rows[rng.permutation(len(rows))]))
            out[volume].append(values)
            if rep in (0, 2):
                print(volume, rep, "messages, deterministic, randomized",
                      values["messages"], values["deterministic"], values["randomized"], flush=True)
    weak, loss = read("exact-map-weak.csv"), read("minimax.csv")
    for volume, results in out.items():
        total = 45 * len(all_rows[volume])
        for rep, values in enumerate(results):
            check(values, total, weak[volume, rep], loss[volume, rep])
        summaries(volume, results, total)
        for key in ("blockers", "messages", "bits"):
            print(volume, key, sum(r[key] for r in results))
        for key in METRICS:
            vals = [float(r[key]) * 10**6 / total for r in results]
            print(volume, key, "per million mean, SE", mean(vals), stdev(vals) / 32**.5)
        for key in ("cell_rand_bound", "cell_rand_shared", "randomized"):
            print(volume, key, "over 20 per million",
                  sum(r[key] * 10**6 > 20 * total for r in results))
        print(volume, "randomized minimum and maximum replicate",
              min(range(32), key=lambda i: results[i]["randomized"]),
              max(range(32), key=lambda i: results[i]["randomized"]))
        for a, b in (("randomized", "deterministic"), ("deterministic", "cell_det_shared"),
                     ("deterministic", "cell_det_best_ties"),
                     ("randomized", "cell_rand_shared"), ("deterministic", "cell_rand_shared"),
                     ("cell_det_shared", "cell_rand_shared")):
            print(volume, a, "<,=,>", b, *(sum(int(r[a] > r[b]) - int(r[a] < r[b]) == i
                                              for r in results) for i in (-1, 0, 1)))


if __name__ == "__main__":
    verify()
