"""Post-hoc check. Does a complete audit of the changed decisions reproduce the gate?"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

import moments as m
import replay
import study as s
import trades as t


def setting(x, p, e, mode):
    rule, delta = t.direct_setup(p)
    pos = t.positions(x)
    ids, dg, A = t.direct(x, pos, e, rule, delta, "direct-score")
    active = np.any(p["me6"] != p["projected"], axis=(1, 2))
    if mode == "all":
        constraint = active
    elif mode == "delta":
        constraint = np.zeros(len(active), dtype=bool)
    else:
        raise ValueError(mode)
    block = m.BLOCK[constraint & (m.BLOCK == e).any(axis=1)]
    extra = x[ids][:, block].prod(axis=2).T
    if mode == "delta":
        extra = dg[None, :]
    A = np.unique(np.vstack((A, extra)), axis=0)
    return ids, dg, A


def profile(x, p):
    rule, delta = t.direct_setup(p)
    scores = s.hits(delta, s.encode(x))
    return dict(total=int(scores.sum()), squares=int(scores @ scores), **s.gates(scores, 164))


def search(x, p, mode="all", nodes=10, trials=45, direction=1):
    x = x.copy()
    x0 = x.copy()
    active = np.any(p["me6"] != p["projected"], axis=(1, 2))
    rule, delta = t.direct_setup(p)
    base = s.hits(delta, s.encode(x))
    original = profile(x, p)
    print("Before", original, flush=True)
    ranked = []
    for e in range(45):
        ix, dg, A = setting(x, p, e, mode)
        objective = direction * ((base[ix] + dg)**2 - base[ix]**2)
        lp = linprog(-objective, A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1))
        assert lp.success
        ranked.append((-lp.fun, e))
    steps = []
    print("Single-edge LPs", sorted(ranked, reverse=True)[:5], flush=True)
    for _, e in sorted(ranked, reverse=True)[:trials]:
        ix, dg, A = setting(x, p, e, mode)
        objective = direction * ((base[ix] + dg)**2 - base[ix]**2)
        trial = milp(-objective, integrality=1, bounds=Bounds(0, 1),
                     constraints=LinearConstraint(A, 0, 0),
                     options=dict(node_limit=nodes, mip_rel_gap=.05))
        if trial.x is None:
            print(e, "skipped", flush=True)
            continue
        z = np.rint(trial.x).astype(int)
        assert np.isin(z, (0, 1)).all() and not (A @ z).any()
        if z @ objective <= 0:
            print(e, "unchanged", flush=True)
            continue
        x[ix[z > 0], e] *= -1
        base[ix] += z * dg
        assert np.array_equal(base, s.hits(delta, s.encode(x)))
        t.validate(x, x0, p, "direct-score")
        if mode == "all":
            assert np.array_equal(m.private_count(x)[active], m.private_count(x0)[active])
        now = profile(x, p)
        assert now["total"] == original["total"]
        row = dict(edge=e, swaps=int(z.sum()), **now)
        steps.append(row)
        print(row, flush=True)
        if (now["cautious"] != original["cautious"] and
                (now["statistic"] < 15 or now["statistic"] > 25)):
            break
    return x, dict(mode=mode, nodes=nodes, trials=trials, direction=direction, before=original,
                   after=profile(x, p), steps=steps)


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("path", type=Path)
    cli.add_argument("--private", type=Path, default=s.ROOT / "fitted")
    cli.add_argument("--mode", default="all")
    cli.add_argument("--nodes", type=int, default=10)
    cli.add_argument("--trials", type=int, default=45)
    cli.add_argument("--direction", type=int, choices=(-1, 1), default=1)
    cli.add_argument("--limit", type=int, default=12)
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    recipe = json.loads(args.path.read_text())
    p, _ = s.resume("gate", args.private, Path(__file__).parent)
    x = replay.steps(s.cohort("E"), p, recipe, False, args.limit)
    y, report = search(x, p, args.mode, args.nodes, args.trials, args.direction)
    report["limit"] = args.limit
    if args.out:
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
