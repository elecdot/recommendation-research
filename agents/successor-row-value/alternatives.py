"""Cheap history, dropout and generic compression controls."""

import argparse
import numpy as np
from data import ART, HERE
from study import bank_path, binary
from inference import DIS, MARGINS, Z, write
from trial import Trial
from selection import CAL
from external import TEST as OTTO
from news import TEST as NEWS
import subprocess


def collect(ds, dates, tag):
    result = [[] for _ in range(9)]
    for date in dates:
        t = Trial(ds, date, tag)
        out = ART / "cheap-history" / f"{ds}-{date}"
        subprocess.run(
            [
                binary("alternatives"),
                bank_path(ds, date),
                ART / "queries" / f"{ds}-{date}.bin",
                out,
            ],
            check=True,
        )
        ranks = np.fromfile(out / "ranks.bin", "u1").reshape(9, len(t.q), 5)
        sizes = np.fromfile(out / "bytes.bin", "<u2").reshape(9, len(t.a))
        ref = t.events[..., 1]
        assert np.all(ranks[:, :, 0] == ref[None, :, 0])
        for i in range(9):
            x = ranks[i]
            data = np.column_stack(
                [
                    t.mask.sum(axis=1),
                    np.ones(len(x)),
                    (((ref > 0).astype(np.int8) - (x > 0)) * t.mask).sum(axis=1),
                    ((DIS[ref] - DIS[x]) * t.mask).sum(axis=1),
                    sizes[i, t.groups],
                    ((x > 0) & t.mask).sum(axis=1),
                    (DIS[x] * t.mask).sum(axis=1),
                ]
            )
            result[i].append((t.q[:, 1], t.weight * data))
    return result


def stats(blocks):
    _, ix = np.unique(np.concatenate([x[0] for x in blocks]), return_inverse=True)
    v = np.concatenate([x[1] for x in blocks])
    v = np.stack([np.bincount(ix, weights=a) for a in v.T])
    den = v[0]
    g = (den > 0).sum()

    def interval(x):
        m = x.sum() / den.sum()
        se = np.sqrt(g / (g - 1)) * np.linalg.norm(x - m * den) / den.sum()
        return m, m + Z * se

    h, hu = interval(v[2])
    d, du = interval(v[3])
    return dict(
        hit=v[5].sum() / den.sum(),
        ndcg=v[6].sum() / den.sum(),
        wire=v[4].sum() / v[1].sum(),
        loss_hit=h,
        loss_ndcg=d,
        hit_upper=hu,
        ndcg_upper=du,
        qualifies=hu <= MARGINS[0] and du <= MARGINS[1],
    )


def run(ds):
    cal = [stats(a) for a in collect(ds, CAL[ds], "verify-cal")]
    # Strongest under the predeclared dual-endpoint trade-off, plus all individual results.
    best = min(
        range(9),
        key=lambda i: max(
            cal[i]["hit_upper"] / MARGINS[0], cal[i]["ndcg_upper"] / MARGINS[1]
        ),
    )
    rows = [
        dict(dataset=ds, policy=i, selected=i == best, **stats(a))
        for i, a in enumerate(collect(ds, OTTO if ds == "otto" else NEWS, "test"))
    ]
    write(HERE / "results" / f"{ds}-history.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    run(p.parse_args().ds)
