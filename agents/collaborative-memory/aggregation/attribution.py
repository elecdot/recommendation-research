"""Post hoc: decompose the same two-answer rule contrast without refitting it."""
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np

from gauge import (AUDIT_SEED, D, context_values, hist, panel, pick, save, training,
                   user_utilities)
from panel import fit_maxent, space


def moments(x):
    return x.T @ x / len(x)


def expansion(d, f, maximum):
    z = 2*space(d)-1
    tables = []
    for j in range(maximum+1):
        products = np.array([np.prod(z[:, t], axis=1) for t in combinations(range(d), j)])
        coefficients = products @ f / len(f)
        tables.append(products.T @ coefficients)
    tables = np.stack(tables, axis=1)
    np.testing.assert_allclose(tables.sum(axis=1), f, atol=1e-12)
    return tables


def linearized(empirical, projected, payoff):
    # Delta method for the residual E_emp f - E_ME(E_emp T) f.
    d = int(np.log2(len(empirical)))
    x = space(d)
    i, j = np.triu_indices(d)
    stats = x[:, i] * x[:, j]
    centered = stats - projected @ stats
    derivative = np.linalg.solve((centered.T*projected) @ centered,
                                 centered.T @ (projected * payoff))
    r = payoff-centered @ derivative
    return r - empirical @ r


def summarize(x, pay, series, pair, cohort):
    dist = hist(x)
    fitted, err = fit_maxent(moments(x))
    oracle_pair = pick(context_values(fitted, 2))
    effect = dist @ pay
    shift = fitted @ pay
    res = linearized(dist, fitted, pay)
    se = sqrt((dist @ (res**2))/(len(x)-1))
    score = user_utilities(oracle_pair, 2) - user_utilities(pair, 2)
    constant, single, two, three = dist @ series
    assert abs(constant) < 1e-13
    return dict(cohort=cohort, n=len(x), contrast=effect, linear=single, pair=two,
                triple=three, projected=shift, residual=effect-shift,
                residual_se=se, target_pair_refit=dist @ score, max_ising_error=err)


def disjoint(part, pilot, pay, series, pair):
    """Use one half's aggregated counts to forecast choices on the other half."""
    x = panel(part)
    first, last = np.array_split(np.random.default_rng([AUDIT_SEED, part]).permutation(len(x)), 2)
    assert len(x) % 2 == 0 and set(first).isdisjoint(last)
    odds = hist(x[last])
    initial = hist(pilot)
    early = hist(x[first])
    pilot_me = fit_maxent(moments(pilot))[0]
    fresh_me = fit_maxent(moments(x[first]))[0]
    recalibrated = pick(context_values(fresh_me, 2))
    change = user_utilities(recalibrated, 2)-user_utilities(pair, 2)
    def contribution(degree):
        return (early-initial) @ series[:, :degree+1].sum(axis=1)

    return dict(cohort=part, n=len(last), old=initial @ pay,
                simple_update=initial @ pay + contribution(1),
                pair_update=initial @ pay + contribution(2),
                target_me=fresh_me @ pay,
                target_me_plus_old_residual=(fresh_me + initial - pilot_me) @ pay,
                first_half_direct=early @ pay, actual=odds @ pay,
                actual_se=np.sqrt((odds @ ((pay-odds @ pay)**2))/(len(last)-1)),
                target_pair_refit_change=odds @ change)


if __name__ == "__main__":
    train, dev = training()
    fitted, _ = fit_maxent(moments(train))
    ref = pick(context_values(fitted, 2))
    raw = pick(context_values(hist(train), 2))
    payoff = user_utilities(raw, 2) - user_utilities(ref, 2)
    series = expansion(D, payoff, 3)
    results = [summarize(x, payoff, series, ref, sample)
               for sample, x in [("fit", train), ("dev", dev),
                                 ("vol2", panel(2)), ("vol3", panel(3))]]
    save(Path("panel_results/attribution.csv"), results)
    save(Path("panel_results/disjoint.csv"),
         [disjoint(part, dev, payoff, series, ref) for part in (2, 3)])
