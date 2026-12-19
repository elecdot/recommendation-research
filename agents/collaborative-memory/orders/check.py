"""Mechanical and adversarial checks. No survey input or private output."""
from itertools import product

import numpy as np

import moments as fit
import study as alg


def direct(orders, rule):
    """Use list.index on item identifiers and literal comparisons, no sign table."""
    edges = fit.pairs(10)
    out = []
    for rank in orders.tolist():
        count = 0
        for j, block in enumerate(fit.BLOCK):
            yes = [rank.index(edges[k][0]) < rank.index(edges[k][1]) for k in block]
            for t in range(3):
                h, l = [yes[i] for i in range(3) if i != t]
                count += int((rule[j, t, 2 * h + l] > 0) == yes[t])
        out.append(count)
    return np.array(out)


def check_masses(x, rule):
    ctx, joint = fit.empirical(x)
    assert np.max(np.abs(ctx.sum(axis=2) - 1)) < 1e-12
    assert np.all(ctx + 1e-12 >= np.abs(joint))
    code = alg.encode(x)
    for j in range(0, len(fit.BLOCK), 31):
        y = x[:, fit.BLOCK[j]]
        for t in range(3):
            obs = [i for i in range(3) if i != t]
            for h, setting in enumerate(product([-1, 1], repeat=2)):
                match = np.all(y[:, obs] == setting, axis=1)
                assert abs(joint[j, t, h] - y[match, t].sum() / len(x)) < 1e-12
                assert abs(ctx[j, t, h] - match.mean()) < 1e-12
    score = .5 + .5 * fit.expected(rule, joint)
    direct_counts = alg.hit_table(rule)[np.arange(alg.NB), code].mean(axis=0) / 3
    assert np.max(np.abs(score - direct_counts)) < 1e-12


def run():
    assert alg.NB == 3150 and len(set(map(tuple, fit.BLOCK))) == 3150
    keys = []
    for v in fit.BLOCK:
        edges = tuple(fit.pairs(10)[j] for j in v)
        items = sorted(e for pair in edges for e in pair)
        assert len(set(items)) == 6 and list(edges) == sorted(edges)
        keys.append((items, edges))
    assert keys == sorted(keys)
    assert np.array_equal(np.sort(np.concatenate(list(alg.SPLIT.values()))), np.arange(5000))
    assert np.array_equal(np.flatnonzero(alg.mask(np.zeros(alg.NB))), np.arange(alg.K))
    assert alg.costs()["identities"] == 1472
    assert np.array_equal(fit.choose(np.array([0., -1e-12, -1e-9])), [1, 1, -1])
    assert np.max(abs(fit.TRIP.sum(axis=0))) == 0
    rng = np.random.default_rng(48111)
    orders = np.argsort(rng.normal(size=(180, 10)) + .1 * np.arange(10), axis=1)
    x = alg.signs(orders)
    check_masses(x, 2 * rng.integers(0, 2, size=(alg.NB, 3, 4)) - 1)
    actions, s = alg.selection(x[:90], x[90:120])
    assert s["rank"] <= 7
    assert np.array_equal(actions["full"], fit.choose(fit.empirical(x[:90])[1]))
    assert set(actions.keys()) == set(alg.METHODS)
    trained, gate = alg.acquire(actions, x[:120], x[120:150])
    ev = alg.evaluate(trained, gate, x[150:])
    assert len(ev["primary"]) == 6
    code = alg.encode(x[150:])
    for k, rule in trained.items():
        counts = alg.hits(alg.hit_table(rule), code)
        assert np.array_equal(counts[:2], direct(orders[150:152], rule))
        table = ev["comparison_to_old_me6"]
        assert table[k]["hits"] - table["me6"]["hits"] == (
            table[k]["benefits"] - table[k]["harms"]
        )
    # Direct positive count, expanded into an actual mask and compared with forecasts.
    for k in alg.LISTS:
        for split, flag in ((x[:90], "training"), (x[90:120], "calibration")):
            loc = alg.encode(split)
            cost = alg.hits(alg.hit_table(actions[k]) - alg.hit_table(actions["me6"]), loc)
            forecast = s["lists"][k]["forecast_1k"][flag]
            assert abs(1000 * cost.mean() / alg.NQ - forecast) < 1e-12
    # Linear-order dependencies and the actual smoothing measure.
    a, _, check = fit.fit(np.repeat(x[:1], 10, axis=0))
    assert check["me6_moment"] < 1e-6
    opposite = np.vstack((x[:1], -x[:1]))
    b, _, diagnostic = fit.fit(opposite)
    assert b["single"].min() == 1
    first, second = fit.low(2, fit.table(opposite), True)
    assert abs(fit.me3(first, second)[0]).max() < 1e-12
    assert abs(fit.me6(2, fit.table(opposite))[0]).max() < 1e-11
    # Exact contact with the price and the null at zero.
    boundary = np.r_[np.ones(189, int), np.zeros(11, int)]
    assert not alg.gates(boundary, 1)["point"]
    assert alg.gates(np.ones(500, int), 1)["cautious"]
    assert not alg.gates(-np.ones(500, int), 1)["point"]
    assert not alg.gates(np.zeros(500, int), 0)["cautious"]
    assert alg.gates(np.zeros(500, int), 0, 0.)["statistic"] is None
    assert alg.gates(np.zeros(500, int), 3, 0.)["statistic"] == 1.
    long = np.repeat([51, -44], [3000, 4000])
    for y in (long, long[::-1]):
        result = alg.gates(y, 164)
        assert not result["cautious"] and 4.06e-13 < result["statistic"] < 4.07e-13
    huge = alg.gates(np.full(8000, 51), 164)
    assert huge["cautious"] and huge["statistic"] is None and huge["log_statistic"] > 709
    print("Checks passed. Synthetic fitted moment errors", s["diagnostics"], diagnostic)


if __name__ == "__main__":
    run()
