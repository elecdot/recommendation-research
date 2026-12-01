"""Chronological conditional-utility predictors and simple reach comparators."""

import argparse
from collections import defaultdict
import json

import numpy as np
from models import old_origins
from study import bank_path

OLD_DATA = ("yoochoose", "retailrocket", "globo")
SCORES = [
    "rank",
    "pop",
    "reach",
    "impact",
    "turnover",
    "plug",
    "source",
    "learn",
    "transfer",
    "residual",
    "placebo",
    "safe",
    "cost",
]
FEATURES = [
    "reach",
    "cloud_prior",
    "prior_visits",
    "anchor_support",
    "source_support",
    "source_pop",
    "reciprocal_rank",
    "plug_hit",
    "plug_dcg",
    "turnover",
    "order_change",
    "fallback_mass",
    "self_prob",
    "row_length",
    "standalone_cost",
    "incumbent",
    "source_is_anchor",
    "mean_fresh",
]
F = len(FEATURES)


def arrays_at(ds, date):
    b = bank_path(ds, date)
    x = np.memmap(b / "features.bin", dtype="<f4", mode="r").reshape(-1, F)
    ids = np.memmap(b / "rows.bin", dtype="<u4", mode="r").reshape(-1, 4)
    y = np.memmap(b / "labels.bin", dtype="<f8", mode="r").reshape(-1, 6)
    return x, ids, y


def basis(x, repeat):
    h, d, t = x[:, 7], x[:, 8], x[:, 9]
    reliability = np.log1p(x[:, 4]) / 8
    return np.column_stack(
        [
            np.ones(len(x)),
            h,
            d,
            t,
            x[:, 10],
            x[:, 11],
            x[:, 12],
            reliability,
            np.log1p(x[:, 2]) / 6,
            x[:, 6],
            x[:, 13] / 8,
            x[:, 15],
            x[:, 16],
            h * reliability,
            d * reliability,
            h * x[:, 11],
            d * x[:, 11],
            h * repeat,
            d * repeat,
            t * repeat,
            x[:, 10] * repeat,
            x[:, 11] * repeat,
            repeat * np.ones(len(x)),
        ]
    )


def train(pairs):
    gram = None
    rhs = None
    state = defaultdict(lambda: np.zeros(3))
    for ds, date in pairs:
        x, ids, y = arrays_at(ds, date)
        active = y[:, 0] > 0
        if not active.any():
            continue
        repeat = bool(
            int(
                json.loads((bank_path(ds, date) / "info.json").read_text())[
                    "config"
                ].split()[6]
            )
        )
        z = basis(x[active], repeat).astype(float)
        label = y[active]
        target = np.column_stack([label[:, 1] - label[:, 2], label[:, 3]])
        weight = label[:, 0]
        g = (z.T * weight) @ z
        v = z.T @ target
        gram = g if gram is None else gram + g
        rhs = v if rhs is None else rhs + v
        cols = np.column_stack([weight, target])
        src = ids[active, 1]
        uniq, inv = np.unique(src, return_inverse=True)
        agg = np.column_stack([np.bincount(inv, weights=cols[:, j]) for j in range(3)])
        for s, a in zip(uniq, agg):
            state[ds, int(s)] += a
    reg = np.eye(len(gram)) * max(1.0, gram[0, 0] * 0.0005)
    reg[0, 0] = 1e-7
    beta = np.linalg.solve(gram + reg, rhs)
    return beta, state


def old_fit():
    return [
        (ds, d)
        for ds in OLD_DATA
        for d in old_origins(ds)[: max(2, len(old_origins(ds)) // 2)]
    ]


def combine(h, d):
    # Keep a row if either endpoint benefits; shares scale by the prespecified loss margins.
    return np.maximum(0, h) + 2.5 * np.maximum(0, d)


def scores(ds, date, old, local):
    # Confirmation may have labels on disk for evaluation. Prediction opens only features and IDs.
    b = bank_path(ds, date)
    x = np.memmap(b / "features.bin", dtype="<f4", mode="r").reshape(-1, F)
    ids = np.memmap(b / "rows.bin", dtype="<u4", mode="r").reshape(-1, 4)
    p = np.lib.format.open_memmap(
        b / "scores.npy", dtype="<f4", mode="w+", shape=(len(x), len(SCORES))
    )
    cond = np.lib.format.open_memmap(
        b / "conditional.npy", dtype="<f4", mode="w+", shape=(len(x), 6)
    )
    repeat = bool(int(json.loads((b / "info.json").read_text())["config"].split()[6]))
    state = local[1]
    totals = sum((a for (dataset, _), a in state.items() if dataset == ds), np.zeros(3))
    if not totals[0]:
        totals = sum(state.values(), np.zeros(3))
    mean = totals[1:] / max(totals[0], 1)
    for start in range(0, len(x), 50000):
        v = x[start : start + 50000]
        meta = ids[start : start + 50000]
        z = basis(v, repeat)
        transferred = np.clip(z @ old[0], -1, 1)
        fitted = np.clip(z @ local[0], -1, 1)
        unique, inverse = np.unique(meta[:, 1], return_inverse=True)
        s = np.asarray([state.get((ds, int(key)), (0.0, 0.0, 0.0)) for key in unique])[
            inverse
        ]
        # A simple historical per-source paired-error estimate, with shrinkage when rarely activated.
        emp = (s[:, 1:] + 20 * fitted) / (s[:, :1] + 20)
        unconditional = (s[:, 1:] + 20 * mean) / (s[:, :1] + 20)
        w = v[:, 0]
        impact = combine(v[:, 7], v[:, 8])
        learned = combine(fitted[:, 0], fitted[:, 1])
        adjusted = combine(emp[:, 0], emp[:, 1])
        p[start : start + len(v)] = np.column_stack(
            [
                v[:, 6],
                v[:, 5],
                w,
                impact,
                w * (v[:, 9] + 0.25 * v[:, 10]),
                w * impact,
                w * combine(unconditional[:, 0], unconditional[:, 1]),
                w * learned,
                w * combine(transferred[:, 0], transferred[:, 1]),
                w * adjusted,
                np.zeros(len(v)),
                w * (0.05 + adjusted),
                v[:, 14],
            ]
        )
        cond[start : start + len(v)] = np.column_stack([fitted, emp, transferred])
    # Placebo rotates the conditional predictions among rows of comparable reach in each packet.
    groups = np.fromfile(b / "anchors.bin", "<u4").reshape(-1, 4)
    for _, off, n, _ in groups:
        off, n = int(off), int(n)
        if not n:
            continue
        sub = slice(off, off + n)
        v = x[sub]
        order = np.argsort(v[:, 0], kind="stable")
        vals = combine(cond[sub, 2], cond[sub, 3]).copy()
        for ix in np.array_split(order, max(1, n // 8)):
            vals[ix] = np.roll(vals[ix], max(1, len(ix) // 2))
        p[sub, 10] = v[:, 0] * vals
    p.flush()
    cond.flush()
    with (b / "scores.bin").open("wb") as f:
        for i in range(0, len(p), 50000):
            p[i : i + 50000].tofile(f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=[*OLD_DATA, "otto", "adressa"])
    parser.add_argument("dates", nargs="*")
    args = parser.parse_args()
    prior = train(old_fit())
    if args.dataset == "otto":
        local = train([("otto", "2022-08-24T22"), ("otto", "2022-08-25T22")])
    elif args.dataset == "adressa":
        local = train([("adressa", "2017-01-04T12"), ("adressa", "2017-01-04T18")])
    else:
        local = prior
    for date in args.dates or old_origins(args.dataset):
        scores(args.dataset, date, prior, local)
