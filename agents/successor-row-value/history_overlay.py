"""Hold packet bytes fixed and give each decoder the same inexpensive recency rule."""

import argparse
import subprocess
import numpy as np
from data import ART, HERE, arrays, ms
from study import bank_path, binary
from inference import Paired, write
from selection import CAL, locked
from news import TEST as NEWS
from external import TEST as OTTO
from trial import Trial


def generate(ds, date, tag, distinct):
    t = Trial(ds, date, tag)
    q = t.q
    out = t.dir / ("distinct-ranks.bin" if distinct else "repeat-ranks.bin")
    qpath = ART / "queries" / f"{ds}-{date}.bin"
    if distinct:
        part = ("test" if ds == "otto" else "all") if tag == "test" else "train"
        offsets, times, items, users = arrays(ds, part)
        start = ms(date)
        end = start + t.man["hours"] * 3600000
        altered = np.array(q)
        for i, (s, uid) in enumerate(q[:, :2]):
            j, k = offsets[int(s) : int(s) + 2]
            it = items[j:k]
            tm = times[j:k]
            keep = np.r_[True, it[1:] != it[:-1]] & (tm < end)
            it = it[keep][:6]
            tm = tm[keep][:6]
            n = len(it)
            assert n and tm[0] == q[i, 9] and it[0] == q[i, 3]
            altered[i, 2] = n
            altered[i, 3:9] = np.pad(it, (0, 6 - n), mode="edge")
            altered[i, 9:] = np.pad(tm, (0, 6 - n), mode="edge")
        qpath = t.dir / "distinct-queries.bin"
        altered.astype("<u8").tofile(qpath)
    subprocess.run(
        [binary("cross"), bank_path(ds, date), t.dir, qpath, out], check=True
    )


def engine(ds, dates, tag, distinct):
    p = Paired(ds, dates, tag)
    for t in p.trials:
        if distinct:
            t.q = np.memmap(t.dir / "distinct-queries.bin", "<u8", "r").reshape(-1, 15)
            t.mask = (np.arange(1, 6) < t.q[:, 2, None]) & (np.arange(5) > 0)
        fname = "distinct-ranks.bin" if distinct else "repeat-ranks.bin"
        t.ranks = np.memmap(t.dir / fname, "u1", "r").reshape(len(t.names), len(t.q), 5)
    p.event_n = np.concatenate([t.mask.sum(axis=1) for t in p.trials])
    p.en = p.cluster(p.event_n)
    p.N = p.en.sum()
    p.scale = np.sqrt((p.en > 0).sum() / ((p.en > 0).sum() - 1)) / p.N
    return p


def run(ds):
    roles = locked(ds)
    dates = OTTO if ds == "otto" else NEWS
    rows = []
    details = []
    from selection import SIMPLE, VALUE
    from trial import parse

    for distinct in [False, True]:
        for phase, days in [("verify-cal", CAL[ds]), ("test", dates)]:
            for d in days:
                generate(ds, d, phase, distinct)
        dev = engine(ds, CAL[ds], "verify-cal", distinct)
        val = engine(ds, dates, "test", distinct)
        choices = {
            k: roles[k]
            for k in [
                "reference",
                "history",
                "simple",
                "value",
                "exact",
                "secondary_simple",
                "secondary_value",
            ]
        }
        stats = {n: dev.stats(n) for n in dev.names}
        for family, methods in [("retuned_simple", SIMPLE), ("retuned_value", VALUE)]:
            possible = [
                r
                for n, r in stats.items()
                if (parse(n).method in methods or n == roles["exact"])
                and r["pass_both"]
            ]
            choices[family] = min(possible, key=lambda r: (r["bytes"], -r["ndcg"]))[
                "name"
            ]
        for role, name in choices.items():
            rows.append(
                dict(
                    dataset=ds,
                    collapse_immediate=distinct,
                    role=role,
                    **val.stats(name),
                )
            )
        for t in val.trials:
            ref = t.ranks[t.index[roles["reference"]]]
            plain = t.ranks[t.index[roles["history"]]]
            it = t.q[:, 3:9]
            adj = it[:, 1:] == it[:, :-1]
            repeat = np.stack(
                [np.any(it[:, :i] == it[:, i, None], axis=1) for i in range(1, 6)],
                axis=1,
            )
            for label, mask in [
                ("adjacent", t.mask & adj),
                ("revisit", t.mask & repeat & ~adj),
                ("discovery", t.mask & ~repeat),
            ]:
                details.append(
                    dict(
                        dataset=ds,
                        distinct=distinct,
                        origin=t.man["start"],
                        stratum=label,
                        n=int(mask.sum()),
                        weight=t.weight,
                        graph_hits=int(((ref > 0) & mask).sum()),
                        list_hits=int(((plain > 0) & mask).sum()),
                    )
                )
    write(HERE / "results" / f"{ds}-history-overlay.csv", rows)
    write(HERE / "results" / f"{ds}-history-overlay-events.csv", details)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    run(p.parse_args().ds)
