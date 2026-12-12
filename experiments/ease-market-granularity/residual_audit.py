"""Post-outcome sensitivity of the strongest jointly fitted walk to a fixed magnitude substitution.

No new optimization. The trial's recorded mixture coefficients are read only.
"""

import argparse
import os

import numpy as np
from common import CACHE, KS, OUT, digest, load
from context import context, development
from metrics import paired
from operating import propagation_rules, score_positions
from pivots import get_operator
from readout import deployed, folder, read_events
from sealed import open_role, verify
from serving import Runtime, pack_propagation, pack_sparse
from study import write_rows
from supplement import G, make

ROSTER = (
    "fixed_without",
    "mean",
    "rows_16",
    "rows_8",
    "rows_4",
    "absolute_4",
    "with_M",
    "static",
    "direct",
)


def build(ctx):
    spec = load(OUT / ctx.name / "stress/direct.json")["with_M"]
    lam, nu, b = spec["params"]
    assert [lam, nu, b] == [0.4375, -7.03125, 0.375]
    count = propagation_rules(ctx.name)["walk_centered_best"]["count"]
    op = get_operator(ctx, "walk")
    base = pack_propagation(op, ctx.sc.freq, "hard", count, lam, -nu)
    products = {"fixed_without": Runtime(base)}
    for label, feature in (
        ("mean", G),
        ("rows_16", "prune:rows:0.0625"),
        ("rows_8", "prune:rows:0.125"),
        ("rows_4", "prune:rows:0.25"),
        ("absolute_4", "prune:abs:0.25"),
        ("with_M", "full"),
    ):
        branch = make(ctx, feature, None)
        blob = base.copy()
        if feature == G:
            pack_sparse(blob, "proxy", branch.groups.table * np.float32(b), branch.groups.codes)
        else:
            pack_sparse(blob, "proxy", branch.explicit * np.float32(b))
        products[label] = Runtime(blob)
    products["static"] = deployed(ctx.name, "walk_static_centered")
    products["direct"] = deployed(ctx.name, "graph_walk")
    assert tuple(products) == ROSTER
    return products


def prices(models):
    assert os.getenv("OMP_NUM_THREADS") == os.getenv("OPENBLAS_NUM_THREADS") == "1"
    os.sched_setaffinity(0, {load(OUT / "timing/machine.json")["affinity"]})
    rng = np.random.default_rng(929875)
    valid = development("fsq", "validation").h
    subset = valid[rng.permutation(valid.shape[0])[:512]]
    time_us = {key: [] for key in models}
    size = {}
    for label, model in models.items():
        staging = CACHE / "fsq/packed" / ("residual-" + label + ".npz")
        model.save(staging)
        _, _, scratch, _ = model.predict(subset)
        size[label] = {
            "model": label,
            "bytes": model.payload(),
            "file": staging.stat().st_size,
            "scratch": int(scratch),
            "sha": digest(staging),
        }
    for _ in range(9):
        idx = rng.permutation(512)
        x = subset[idx]
        for key in rng.permutation(ROSTER):
            model = models[key]
            model.predict(x[:16])
            t = model.predict(x)[1]
            time_us[key].append(t)
    rows = []
    for label in ROSTER:
        x = np.stack(time_us[label])
        rows.append(
            dict(
                **size[label],
                mean_us=x.mean(),
                p50_us=np.median(x),
                p95_us=np.quantile(x, 0.95),
                min_mean=x.mean(1).min(),
                max_mean=x.mean(1).max(),
            )
        )
    write_rows(OUT / "posthoc/paired-walk-cost.csv", rows)


def assess(tag, models):
    f = open_role("fsq", tag, True)
    events = {}
    for k, model in models.items():
        ids = model.predict(f.h, max(KS))[0]
        events[k] = score_positions(ids, f, KS)[0]
    baseline = read_events("fsq", tag, ["packed"])["ndcg"]
    with np.load(folder("fsq", tag) / "replicas.npz") as archive:
        np.testing.assert_array_equal(events["with_M"], archive["walk_with_M"])
    np.testing.assert_array_equal(events["direct"], baseline["graph_walk"])
    np.testing.assert_array_equal(events["static"], baseline["walk_static_centered"])
    events["retuned_without"] = baseline["walk_centered_best"]
    controls = [("with_M", k) for k in events if k != "with_M"] + [
        (k, "static") for k in ROSTER[1:6]
    ]
    result = []
    for a, b in controls:
        for j, cut in enumerate(KS):
            x = events[a][:, j]
            y = events[b][:, j]
            broad = paired(x, y, len(controls) * len(KS) * 3)
            result.append(
                dict(lhs=a, rhs=b, k=cut, **paired(x, y), wide_lo=broad["lo"], wide_hi=broad["hi"])
            )
    write_rows(OUT / "assessment" / f"fsq-{tag}" / "walk-retention.csv", result)
    print(
        tag,
        [
            (r["rhs"], round(r["delta"], 7), round(r["wide_hi"], 7))
            for r in result
            if r["k"] == 100 and r["lhs"] == "with_M"
        ],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", choices=("time", "assess"))
    opt = p.parse_args()
    verify("fsq")
    fleet = build(context("fsq"))
    if opt.job == "time":
        prices(fleet)
    else:
        for role in ("suffix", "test", "chronology"):
            assess(role, fleet)
