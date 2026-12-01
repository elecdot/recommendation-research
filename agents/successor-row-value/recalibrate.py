"""Assess historical recalibration of the pre-frozen menu using only completed periods."""

import argparse
import numpy as np
from data import HERE
from models import build, queries
from study import prepare_bank
from learn import train, old_fit, scores
from selection import locked, final, CAL, SIMPLE, VALUE
from inference import DIS, MARGINS, Z, write
from trial import Trial, parse
from news import TEST as NEWS
from external import TEST as OTTO


def extra_news():
    local = train([("adressa", "2017-01-04T12"), ("adressa", "2017-01-04T18")])
    old = train(old_fit())
    for date in ["2017-01-05T06", "2017-01-05T18"]:
        build("adressa", date)
        queries("adressa", date, "train", 6, 10000, date)
        prepare_bank("adressa", date)
        scores("adressa", date, old, local)
        final("adressa", [date], "verify-cal")


def measure(ts, name, reference):
    all_uid = np.concatenate([t.q[:, 1] for t in ts])
    _, grp = np.unique(all_uid, return_inverse=True)
    events = []
    prices = []
    weights = []
    loss_h = []
    loss_d = []
    for t in ts:
        n = name if isinstance(name, str) else name[t.man["start"]]
        x = t.ranks[t.index[n]]
        r = t.ranks[t.index[reference]]
        ev = t.mask.sum(axis=1)
        events.append(t.weight * ev)
        weights.append(np.full(len(ev), t.weight))
        prices.append(t.bytes[t.index[n], t.groups] * t.weight)
        loss_h.append(
            (((r > 0).astype(np.int8) - (x > 0)) * t.mask).sum(axis=1) * t.weight
        )
        loss_d.append(((DIS[r] - DIS[x]) * t.mask).sum(axis=1) * t.weight)

    def ag(v):
        return np.bincount(grp, weights=np.concatenate(v))

    n = ag(events)
    H = ag(loss_h)
    D = ag(loss_d)
    g = (n > 0).sum()

    def interval(x):
        mean = x.sum() / n.sum()
        se = np.sqrt(g / (g - 1)) * np.linalg.norm(x - mean * n) / n.sum()
        return mean, mean + Z * se

    h, hu = interval(H)
    d, du = interval(D)
    return dict(
        bytes=sum(x.sum() for x in prices) / sum(w.sum() for w in weights),
        hit_loss=h,
        hit_upper=hu,
        ndcg_loss=d,
        ndcg_upper=du,
        qualifies=hu <= MARGINS[0] + 1e-12 and du <= MARGINS[1] + 1e-12,
    )


def run(ds):
    roles = locked(ds)
    ref = roles["reference"]
    exact = roles["exact"]
    caldates = (
        CAL[ds]
        if ds == "otto"
        else ["2017-01-05T00", "2017-01-05T06", "2017-01-05T12", "2017-01-05T18"]
    )
    cal = [Trial(ds, d, "verify-cal") for d in caldates]
    dates = OTTO if ds == "otto" else NEWS
    test = [Trial(ds, d, "test") for d in dates]
    cache = {}

    def result(data, n):
        key = (tuple(t.man["start"] for t in data), n)
        if key not in cache:
            cache[key] = measure(data, n, ref)
        return cache[key]

    allrows = []
    tables = []
    for group, methods in [("simple", SIMPLE), ("value", VALUE)]:
        pool = sorted(
            {n for n in roles.values() if parse(n).method in methods} | {exact}
        )
        for strategy in ["earlier_periods", "rolling", "rolling_guard"]:
            selected = {}
            for k, t in enumerate(test):
                history = (
                    cal if strategy == "earlier_periods" else (cal + test[:k])[-4:]
                )
                feasible = []
                for n in pool:
                    r = result(history, n)
                    if not r["qualifies"]:
                        continue
                    if strategy == "rolling_guard" and any(
                        result([p], n)["hit_loss"] > MARGINS[0] + 1e-12
                        or result([p], n)["ndcg_loss"] > MARGINS[1] + 1e-12
                        for p in history
                    ):
                        continue
                    feasible.append((r["bytes"], n))
                n = min(feasible)[1]
                selected[t.man["start"]] = n
                tables.append(
                    dict(
                        dataset=ds,
                        group=group,
                        strategy=strategy,
                        date=t.man["start"],
                        last_completed=history[-1].man["start"],
                        chosen=n,
                    )
                )
            allrows.append(
                dict(
                    dataset=ds,
                    group=group,
                    strategy=strategy,
                    **measure(test, selected, ref),
                )
            )
    write(HERE / "results" / f"{ds}-recalibration.csv", allrows)
    write(HERE / "results" / f"{ds}-recalibration-choices.csv", tables)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["news-extra", "otto", "adressa"])
    a = p.parse_args()
    if a.step == "news-extra":
        extra_news()
    else:
        run(a.step)
