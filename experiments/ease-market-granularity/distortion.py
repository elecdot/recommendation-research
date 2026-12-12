"""Check when a more faithful coefficient approximation changes ranking in the wrong direction."""

import argparse

import numpy as np
from common import OUT
from context import TASKS, context, development, features
from metrics import stable_top
from scoring import membership
from study import write_rows
from supplement import CORRECTED, PLAIN, G, make_branch


def coefficient_error(ctx, ordinary, broadcast):
    """Independent weighted cell sufficient statistics include all zeros except the target."""
    sc = ctx.sc
    w = sc.freq[sc.warm].astype(float)
    code = broadcast.groups.codes
    g = membership(code[sc.warm], w)
    total = np.asarray(g.sum(1)).ravel()
    numerator = (g @ sc.negative[sc.warm]).tocsr()
    positive_mass = (g @ sc.positive[sc.warm].astype(bool)).tocsr()
    weight_sq = float((g @ sc.negative[sc.warm].astype(float).power(2)).sum())
    errors = np.full(3, weight_sq)
    predicted = np.zeros(2)
    shares = np.zeros(4)
    for i in range(len(total)):
        item = numerator.indices[numerator.indptr[i] : numerator.indptr[i + 1]]
        if not len(item):
            continue
        mass = total[i] - np.where(code[item] == i, sc.freq[item], 0)
        support = np.asarray(positive_mass[i, item].toarray()).ravel()
        val = numerator[i, item].toarray().ravel()
        rho = support / mass
        q = ordinary.groups.table[i, item].toarray().ravel().astype(float)
        b = broadcast.groups.table[i, item].toarray().ravel().astype(float)
        np.testing.assert_allclose(q, (1 - rho) * b, atol=1e-9, rtol=3e-7)
        assert np.all(rho < 1)
        for j, (fitted, weight) in enumerate(((q, mass), (b, mass), (b, mass - support))):
            errors[j] += np.dot(weight, fitted**2) - 2 * np.dot(val, fitted)
        predicted += np.array([np.dot(mass, rho**2 * b**2), np.dot(mass, rho * b**2)])
        shares += np.array([len(item), np.sum(support == 0), val.sum(), val[support == 0].sum()])
    np.testing.assert_allclose(errors[1] - errors[[0, 2]], predicted, rtol=2e-6, atol=1e-9)
    return {
        "weight_energy": weight_sq,
        "ordinary_sse": errors[0],
        "broadcast_sse": errors[1],
        "corrected_sse": errors[2],
        "broadcast_minus_ordinary_prediction": predicted[0],
        "broadcast_minus_corrected_prediction": predicted[1],
        "nonempty_negative_cells": int(shares[0]),
        "no_positive_cells": int(shares[1]),
        "negative_mass_share_without_positive": shares[3] / shares[2],
    }


def evaluate(name):
    ctx = context(name)
    candidates = {s: make_branch(ctx, s) for s in (PLAIN, G, CORRECTED)}
    row = coefficient_error(ctx, candidates[PLAIN], candidates[G])
    write_rows(OUT / name / "coefficient-error.csv", [row])
    print(name, row, flush=True)
    screen = development(name, "screen")
    data = {key: np.zeros((3, 4), float) for key in (*candidates, "mean_zero")}
    for h, y, _, _, d, m, base in features(ctx, screen):
        allowed = y != -2
        rankings = np.stack([stable_top(s, l, 500) for s, l in zip(base, y)])
        for key, acc in data.items():
            x = candidates[key].score(h) if key in candidates else d
            for i, top in enumerate((None, 100, 500)):
                if top is None:
                    true, est = m, x
                    valid = allowed
                else:
                    true = np.take_along_axis(m, rankings[:, :top], 1)
                    est = np.take_along_axis(x, rankings[:, :top], 1)
                    valid = np.ones_like(true, dtype=bool)
                t = (true - np.average(true, axis=1, weights=valid)[:, None])[valid].astype(float)
                v = (est - np.average(est, axis=1, weights=valid)[:, None])[valid].astype(float)
                acc[i] += (np.dot(t - v, t - v), np.dot(t, t), np.dot(v, v), len(t))
    rows = []
    for key, acc in data.items():
        for part, (error, truth, approx, n) in zip(("eligible", "off_top100", "off_top500"), acc):
            rows.append(
                {
                    "model": key,
                    "region": part,
                    "positions": int(n),
                    "rmse": np.sqrt(error / n),
                    "relative_rmse": np.sqrt(error / truth),
                    "true_rms": np.sqrt(truth / n),
                    "estimated_rms": np.sqrt(approx / n),
                }
            )
    write_rows(OUT / name / "screen-error.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    evaluate(parser.parse_args().platform)
