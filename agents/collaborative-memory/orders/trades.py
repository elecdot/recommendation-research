"""Exploratory integer witnesses, after opening E. Never store rankings or user outputs."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

import moments as m
import study as s

EDGES = m.pairs(10)
CTX = np.array([1, -1, -1, 1], dtype=np.int64)


def interaction(rule):
    return (rule @ CTX) // 2


def positions(x):
    pos = np.zeros((len(x), 10), int)
    for e, (a, b) in enumerate(EDGES):
        pos[:, a] += x[:, e] < 0
        pos[:, b] += x[:, e] > 0
    return pos


def by_position(x):
    pos = positions(x)
    return np.stack([(pos == i).sum(axis=0) for i in range(10)])


def by_target(x, policy):
    """Exact integer score for each target, aggregated over contexts and people."""
    ctx, joint = m.empirical(x)
    hits = (ctx + joint * policy).sum(axis=2) * (len(x) / 2)
    assert np.max(abs(hits - np.rint(hits))) < 1e-8
    return np.bincount(m.BLOCK.ravel(), np.rint(hits).ravel(), minlength=45).astype(np.int64)


def direct_setup(p):
    base = s.hit_table(p["me6"])
    value = s.hit_table(p["projected"]) - base
    return base, value


def direct(x, pos, e, base, value, mode):
    i, j = EDGES[e]
    rows = np.flatnonzero(abs(pos[:, i] - pos[:, j]) == 1)
    blk, d = np.where(m.BLOCK == e)
    c = s.encode(x[rows])[:, blk]
    change = c ^ (4 >> d)

    def difference(table):
        tab = table[blk]
        k = np.arange(len(blk))
        return (tab[k, change] - tab[k, c]).sum(axis=1)

    A = x[rows, e] * x[rows, :].T
    A[e] = x[rows, e]
    if "score" in mode:
        A = np.vstack([A, difference(base)])
    if "position" in mode:
        at = np.minimum(pos[rows, i], pos[rows, j]) == np.arange(9)[:, None]
        A = np.vstack([A, at * x[rows, e]])
    return rows, difference(value), np.unique(A, axis=0)


def problem(x, pos, e, base, delta, mode):
    """Swap direction of one adjacent comparison. All linear rows use integers."""
    if mode.startswith("direct"):
        return direct(x, pos, e, base, delta, mode)
    i, j = EDGES[e]
    ix = np.flatnonzero(abs(pos[:, i] - pos[:, j]) == 1)
    z = x[ix, e]
    # Given adjacency, comparisons to i and j are duplicates, as in the contracted order.
    success = (x[ix] > 0).astype(int)
    success[:, e] = 1
    A = np.unique(success.T, axis=0)
    if "position" in mode:
        A = np.vstack([A, np.minimum(pos[ix, i], pos[ix, j]) == np.arange(9)[:, None]])
    block, place = np.where(m.BLOCK == e)
    a = m.BLOCK[block, (place + 1) % 3]
    b = m.BLOCK[block, (place + 2) % 3]
    ab = (success[:, a] * success[:, b]).T
    # Lower order components vanish under the balance constraints.
    gain = -2 * z * (delta[block].sum(axis=1) @ ab)
    if "target" in mode:
        weights = np.zeros((45, len(block)), dtype=int)
        for t in range(3):
            weights[m.BLOCK[block, t], np.arange(len(block))] = base[block, t]
        A = np.vstack([A, weights @ ab])
    elif "score" in mode:
        A = np.vstack([A, base[block].sum(axis=1) @ ab])
    if "absent" in mode:
        A = np.vstack([A, ab[base[block].sum(axis=1) != 0]])
    A = A[A.any(axis=1)] * z
    return ix, gain, A


def bounds(x, pos, base, delta, mode):
    estimates = []
    for e in range(45):
        ix, gain, A = problem(x, pos, e, base, delta, mode)
        res = linprog(-gain, A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1))
        assert res.success
        estimates.append(-res.fun)
    return np.array(estimates)


def validate(x, orig, p, mode):
    pos = positions(x)
    assert np.array_equal(x, m.signs(pos.argsort(axis=1)))
    assert np.array_equal(m.table(x), m.table(orig))
    if "position" in mode:
        assert np.array_equal(by_position(x), by_position(orig))
    if "score" in mode or "target" in mode:
        a, b = by_target(x, p["me6"]), by_target(orig, p["me6"])
        assert a.sum() == b.sum()
        if "target" in mode:
            assert np.array_equal(a, b)
    if "absent" in mode:
        k = interaction(p["me6"]).sum(axis=1) != 0
        assert np.array_equal(m.private_count(x)[k], m.private_count(orig)[k])


def evaluate(x, p):
    tab = s.hit_table(p["projected"]) - s.hit_table(p["me6"])
    changes = s.hits(tab, s.encode(x))
    baseline = by_target(x, p["me6"])
    direct = by_target(x, p["projected"])
    hits = int(changes.sum())
    assert int((direct - baseline).sum()) == hits
    bound = int(np.sum((p["projected"] != p["me6"]).any(axis=2)))
    return dict(baseline=int(baseline.sum()), gain=hits, gain_1k=1000 * hits / (len(x) * m.NQ),
                **s.gates(changes, bound))


def transform(x, p, mode, nodes, trials=45, direction=1, verbose=True):
    original = x.copy()
    x = original.copy()
    pos = positions(x)
    base = interaction(p["me6"])
    delta = direction * (interaction(p["projected"]) - base)
    if mode.startswith("direct"):
        base, raw = direct_setup(p)
        delta = direction * raw
    initial = evaluate(original, p)
    logs, total = [], 0
    attempts = []
    for k in range(0, trials, 45):
        priority = bounds(x, pos, base, delta, mode)
        ranking = np.argsort(-priority, kind="stable")
        if verbose:
            print("Single-edge LPs at start of pass", k // 45, priority.max(), priority.sum(), flush=True)
        for edge in ranking[:trials-k]:
            e = int(edge)
            ix, gain, A = problem(x, pos, e, base, delta, mode)
            direct_mode = mode.startswith("direct")
            opt = milp(-gain, integrality=np.ones(len(gain)), bounds=Bounds(0, 1),
                       constraints=LinearConstraint(A, 0, 0),
                       options=dict(node_limit=nodes, mip_rel_gap=.03 if direct_mode else .05))
            attempts.append(e)
            if opt.x is None:
                if verbose:
                    print(e, "skipped", flush=True)
                continue
            take = np.rint(opt.x).astype(int)
            assert np.isin(take, (0, 1)).all() and not np.any(A @ take)
            step = int(gain @ take)
            if step <= 0:
                if verbose:
                    print(e, "unchanged", flush=True)
                continue
            moved = ix[take == 1]
            x[moved, e] *= -1
            i, j = EDGES[e]
            pos[moved, i], pos[moved, j] = pos[moved, j], pos[moved, i]
            assert np.array_equal(positions(x), pos)
            assert np.array_equal(m.table(x), m.table(original))
            total += direction * step
            logs.append(dict(attempt=len(attempts), edge=e, swaps=len(moved), gain=direction * step))
            if verbose:
                print(e, len(moved), step, "aggregate", initial["gain"] + total, flush=True)
    validate(x, original, p, mode)
    final = evaluate(x, p)
    assert final["gain"] - initial["gain"] == total
    return x, dict(initial=initial, final=final, mode=mode, nodes=nodes, trials=trials,
                   direction=direction, priority=attempts, moves=logs,
                   changed_people=int(np.any(x != original, axis=1).sum()),
                   changed_pairs=int(np.sum(x != original)))


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--private", type=Path, default=s.ROOT / "fitted")
    cli.add_argument("--mode", default="score")
    cli.add_argument("--nodes", type=int, default=1)
    cli.add_argument("--trials", type=int, default=45)
    cli.add_argument("--direction", type=int, choices=(1, -1), default=1)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    actions, _ = s.resume("gate", args.private, Path(__file__).parent)
    y, report = transform(s.cohort("E"), actions, args.mode, args.nodes, args.trials, args.direction)
    print(report["initial"], report["final"])
    if args.out:
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
