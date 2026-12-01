"""Choose among frozen packets from forecast risk, or randomized mixtures, at refresh."""

import argparse
import json
import subprocess
import numpy as np
from scipy.optimize import linprog
from data import ART, HERE
from external import TEST as OTTO
from news import TEST as NEWS
from guard import nonce
from inference import DIS, MARGINS, Z, write
from models import directory
from selection import CAL, locked
from study import binary, bank_path
from trial import Trial

MENU = [
    "exact",
    "history",
    "simple",
    "value",
    "half_simple",
    "half_value",
    "zero_simple",
    "zero_value",
    "double_simple",
    "double_value",
]


def gather(ds, dates, tag):
    roles = locked(ds)
    names = list(dict.fromkeys(roles[k] for k in MENU))
    records = []
    for date in dates:
        t = Trial(ds, date, tag)
        b = bank_path(ds, date)
        (t.dir / "menu-indices.tsv").write_text(
            "\n".join(str(t.index[k]) for k in names) + "\n"
        )
        subprocess.run(
            [
                binary("wire_state"),
                b,
                ART / "queries" / f"{ds}-{date}.bin",
                t.dir,
                t.dir / "menu-indices.tsv",
            ],
            check=True,
        )
        risk = np.memmap(
            t.dir / "risk-menu-indices.bin", dtype="<f4", mode="r"
        ).reshape(len(names), len(t.a), 5)
        mo = directory(ds, t.man["model_origin"])
        raw = np.fromfile(mo / "raw.bin", "<u4")
        reach = np.fromfile(mo / "reach_sum.bin", "<f4")
        anchors = np.fromfile(mo / "anchors.bin", "<f4")
        mu = reach.sum(dtype=float) / anchors.sum(dtype=float)
        ix = np.searchsorted(raw, t.a[:, 0])
        valid = (ix < len(raw)) & (raw[np.minimum(ix, len(raw) - 1)] == t.a[:, 0])
        future = np.full(len(ix), mu)
        future[valid] = (reach[ix[valid]] + 12 * mu) / (anchors[ix[valid]] + 12)
        future = np.maximum(future[t.groups], 1e-7)
        q = t.q
        ref = t.events[..., 1]

        def variant(k, name):
            rs = t.ranks[t.index[name]]
            flag = rs > 0
            d = DIS[rs]
            pr = risk[k, t.groups]
            signed = np.maximum(pr[:, 1] / MARGINS[0], pr[:, 2] / MARGINS[1]) / future
            access = pr[:, 0] / future
            return (
                t.bytes[t.index[name], t.groups],
                ((ref > 0).astype(np.int8) * t.mask - flag * t.mask).sum(axis=1),
                ((DIS[ref] - d) * t.mask).sum(axis=1),
                np.where(pr[:, 4] == 0, signed, np.inf),
                np.where(pr[:, 4] == 0, access, np.inf),
            )

        measures = [variant(k, name) for k, name in enumerate(names)]
        mats = [np.column_stack([x[k] for x in measures]) for k in range(5)]
        records.append((q[:, 1], t.weight, t.mask.sum(axis=1), nonce(t.q), mats))
    return names, records


def evaluate(records, selector):
    vals = []
    for uid, w, n, random, m in records:
        choices = selector(m, random)
        pos = np.arange(len(uid))
        vals.append(
            w
            * np.column_stack(
                [
                    n,
                    np.ones(len(uid)),
                    m[0][pos, choices],
                    m[1][pos, choices],
                    m[2][pos, choices],
                ]
            )
        )
    _, ix = np.unique(np.concatenate([x[0] for x in records]), return_inverse=True)
    a = np.stack([np.bincount(ix, weights=x) for x in np.concatenate(vals).T])
    g = (a[0] > 0).sum()
    out = {}
    for j, label in [(3, "hit"), (4, "ndcg")]:
        v = a[j].sum() / a[0].sum()
        se = np.sqrt(g / (g - 1)) * np.linalg.norm(a[j] - v * a[0]) / a[0].sum()
        out["loss_" + label] = v
        out[label + "_upper"] = v + Z * se
    out["bytes"] = a[2].sum() / a[1].sum()
    out["qualifies"] = (
        out["hit_upper"] <= MARGINS[0] + 1e-12
        and out["ndcg_upper"] <= MARGINS[1] + 1e-12
    )
    return out


def chooser(kind, parameter):
    if kind == "mixture":
        cumulative = np.cumsum(parameter)
        cumulative[-1] = 1.0
        return lambda m, u: np.searchsorted(cumulative, u, side="right")
    pos = 3 if kind.startswith("signed") else 4

    def choose(m, u):
        ok = m[pos] <= parameter
        ok[:, 0] = True
        return np.argmin(np.where(ok, m[0], np.inf), axis=1)

    return choose


def calibrate(ds):
    names, records = gather(ds, CAL[ds], "verify-cal")
    locked_rules = []
    for guarded in (False, True):
        for kind in ["reach", "signed", "signed_capped", "mixture"]:
            if kind == "mixture":
                summaries = [
                    [
                        evaluate(
                            [b] if guarded else records,
                            lambda m, u, j=j: np.full(len(u), j, dtype=int),
                        )
                        for j in range(len(names))
                    ]
                    for b in (records if guarded else records[:1])
                ]
                cost = np.mean(
                    [[r["bytes"] for r in block] for block in summaries], axis=0
                )
                ub = np.array(
                    [
                        [r[metric] for r in block]
                        for block in summaries
                        for metric in ["hit_upper", "ndcg_upper"]
                    ]
                )
                fit = linprog(
                    cost,
                    A_ub=ub,
                    b_ub=list(MARGINS) * len(summaries),
                    A_eq=np.ones((1, len(names))),
                    b_eq=[1],
                    bounds=(0, 1),
                )
                if not fit.success:
                    raise ValueError(fit.message)
                params = []
                for fraction in [0, 0.25, 0.5, 0.75, 0.85, 0.95, 1.0]:
                    w = np.maximum(0, fit.x) * fraction
                    w[0] += 1 - w.sum()
                    params.append(w.tolist())
            else:
                if kind == "reach":
                    params = np.r_[0.0, np.geomspace(1e-5, 2.0, 42)].tolist()
                else:
                    params = np.r_[
                        0.0,
                        np.geomspace(
                            0.01, 1.0 if kind == "signed_capped" else 100.0, 42
                        ),
                    ].tolist()
            valid = []
            for param in params:
                f = chooser(kind, param)
                r = evaluate(records, f)
                if r["qualifies"] and (
                    not guarded or all(evaluate([b], f)["qualifies"] for b in records)
                ):
                    valid.append((r["bytes"], param))
            # A negative tolerance always has the structurally exact arm available.
            if valid:
                param = min(valid, key=lambda x: x[0])[1]
            else:
                param = [1.0] + [0.0] * (len(names) - 1) if kind == "mixture" else -1e30
            locked_rules.append(dict(kind=kind, block_guard=guarded, parameter=param))
    (HERE / f"portfolio-{ds}.json").write_text(
        json.dumps({"menu": names, "rules": locked_rules}, indent=2) + "\n"
    )


def report(ds):
    names, records = gather(ds, OTTO if ds == "otto" else NEWS, "test")
    lock = json.loads((HERE / f"portfolio-{ds}.json").read_text())
    assert names == lock["menu"]
    rows = []
    for r in lock["rules"]:
        rows.append(
            dict(
                dataset=ds,
                kind=r["kind"],
                block_guard=r["block_guard"],
                **evaluate(records, chooser(r["kind"], r["parameter"])),
            )
        )
    write(HERE / "results" / f"{ds}-portfolio.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["calibrate", "test"])
    p.add_argument("ds")
    a = p.parse_args()
    (calibrate if a.action == "calibrate" else report)(a.ds)
