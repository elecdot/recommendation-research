"""Replay selected integer perturbations in memory. Does not rely on LP bounds."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

import study as s
import trades as t


def steps(x0, policies, report, verbose=False, limit=999):
    x = x0.copy()
    pos = t.positions(x)
    rule, delta = t.direct_setup(policies)
    mode = report["mode"]
    assert mode in ("direct-score", "direct-score-position")
    before = t.evaluate(x, policies)
    assert before["gain"] == report["initial"]["gain"]
    for row in report["moves"][:limit]:
        e = row["edge"]
        ids, gain, A = t.direct(x, pos, e, rule, report["direction"] * delta, mode)
        ans = milp(-gain, integrality=np.ones(len(gain)), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, 0, 0),
                   options=dict(node_limit=report["nodes"], mip_rel_gap=.03))
        z = np.rint(ans.x).astype(int)
        assert np.isin(z, (0, 1)).all() and not (A @ z).any()
        assert int(gain @ z) == report["direction"] * row["gain"]
        assert int(z.sum()) == row["swaps"]
        x[ids[z > 0], e] *= -1
        pos = t.positions(x)
        if verbose:
            print(e, t.evaluate(x, policies), flush=True)
    t.validate(x, x0, policies, mode)
    full = t.evaluate(x, policies)
    assert full["gain"] == before["gain"] + sum(r["gain"] for r in report["moves"][:limit])
    return x


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser()
    cli.add_argument("path", type=Path)
    cli.add_argument("--private", type=Path, default=s.ROOT / "fitted")
    cli.add_argument("--limit", type=int, default=999)
    args = cli.parse_args()
    recipe = json.loads(args.path.read_text())
    p, _ = s.resume("gate", args.private, Path(__file__).parent)
    steps(s.cohort("E"), p, recipe, True, args.limit)
