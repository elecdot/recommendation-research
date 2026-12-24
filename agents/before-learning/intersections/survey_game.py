"""Post-design comparison of choosing an item half before seeing the rows.

After choosing an item partition, the user partition can still be chosen
optimally for the realized completion. We solve the deterministic game and
give a certificate against randomized strategies. All output is aggregate.
"""

import json
from fractions import Fraction

import numpy as np
from scipy.optimize import LinearConstraint, linprog, milp
from survey_minimum import GOALS, Problem, menu_a


def propose(p, cost):
    res = milp(
        cost,
        integrality=1,
        constraints=LinearConstraint(p.c, p.b, p.b),
        options={"node_limit": 50, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        return None
    w = np.rint(res.x).astype(np.int64)
    return w, p.check(w)


def mix(scores):
    # Search coefficients of a candidate distribution over feasible tables.
    n, m = np.shape(scores)
    res = linprog(
        np.r_[np.zeros(n), 1.0],
        A_eq=np.r_[np.ones(n), 0.0][None, :],
        b_eq=[1.0],
        A_ub=np.c_[np.array(scores).T, -np.ones(m)],
        b_ub=np.zeros(m),
        method="highs",
    )
    assert res.success
    weights = np.maximum(0, np.rint(res.x[:-1] * 10**7)).astype(np.int64)
    den = int(weights.sum())
    assert 0 < den <= 2 * 10**7
    a = np.array(scores, dtype=np.int64)
    assert a.min() >= 0 and a.max() <= 10**4
    # These integer scores and weights prove the bound for every item split.
    worst = int((weights @ a).max())
    return Fraction(worst, den), res.x[:-1], -res.ineqlin.marginals


def play(p):
    num = len(p.lower)
    levels = p.lower.min(1)
    safe = int(levels.max())
    scores = []
    witnesses = []
    seen = set()
    # To bound the guarantee for a single deterministic partition, each
    # such choice must be defeated by at least one compatible table.
    while True:
        current = np.min(scores, 0) if scores else np.full(num, np.inf)
        pending = [i for i in range(num) if current[i] > safe and i not in seen]
        if not pending:
            break
        i = max(pending, key=lambda i: levels[i])
        seen.add(i)
        for median in np.argsort(p.lower[i]):
            if p.lower[i, median] > safe:
                break
            cand = propose(p, p.costs[i, median])
            if cand is None:
                continue
            w, v = cand
            witnesses.append(w)
            scores.append(v)
            if v[i] <= safe:
                break
    assert int(np.min(scores, axis=0).max()) == safe
    det_count = len(scores)

    # Improve a bound on randomized item partitions. A suggestive price
    # vector proposes one median per split, then an integer oracle returns
    # a new completion. We need only validity of the final mixture.
    value, weights, prices = mix(scores)
    best = value
    for j in range(100):
        if value < GOALS[p.k] - 15:
            break
        if j % 4 == 0:
            base = witnesses[np.argmin(np.array(scores) @ prices)]
        elif j % 4 == 1:
            base = None
        elif j % 4 == 2:
            base = witnesses[j % len(witnesses)]
        else:
            base = np.average(np.array(witnesses), axis=0, weights=weights)
        med = (p.lower if base is None else p.costs @ base).argmin(1)
        cand = propose(p, prices @ p.costs[np.arange(num), med])
        if cand is None:
            continue
        w, v = cand
        witnesses.append(w)
        scores.append(v)
        value, weights, prices = mix(scores)
        best = min(best, value)
    assert safe <= best
    return {
        "k": p.k,
        "fixed_item_guarantee_bp": safe,
        "tables_for_fixed_bound": det_count,
        "tables_checked": len(scores),
        "mixed_upper_bp_fraction": str(best),
        "mixed_upper_bp_rounded_up": (
            (best.numerator * 100 + best.denominator - 1) // best.denominator
        )
        / 100,
        "all_table_optima_at_least_bp": GOALS[p.k],
        "strict_loss_even_with_randomization": bool(best < GOALS[p.k]),
    }


if __name__ == "__main__":
    data = menu_a()
    print(json.dumps([play(Problem(data, k)) for k in GOALS], indent=2))
