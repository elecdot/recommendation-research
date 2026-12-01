"""Test conditional row value within frequency-matched sets, including identical successors."""

import argparse
import subprocess
import numpy as np
from data import ART, HERE
from external import TEST as OTTO
from news import TEST as NEWS
from inference import DIS, write
from learn import arrays_at
from study import bank_path, binary
from models import old_origins


def sides(x, ids, signature, score, kind):
    # Pair each ranked row with its mirror inside a pre-outcome-matched stratum.
    # No activity/outcome labels are used to define either side.
    b = np.floor(np.log2(np.maximum(x[:, 0], 1e-12))).astype(np.int16)
    depth = x[:, 13].astype(np.uint8)
    anchored = kind.startswith("anchor")
    if anchored:
        keys = [ids[:, 0], b, depth, ids[:, 2]]
    else:
        keys = [ids[:, 1], signature[:, 0], signature[:, 1], b]
    if kind.endswith("turnover"):
        keys.append(np.rint(x[:, 9] * 10).astype(np.int8))
    o = np.lexsort(
        tuple([ids[:, 1] if anchored else ids[:, 0], score, *reversed(keys)])
    )
    change = np.zeros(len(o) - 1, bool)
    for key in keys:
        change |= key[o[1:]] != key[o[:-1]]
    start = np.r_[0, np.flatnonzero(change) + 1]
    length = np.diff(np.r_[start, len(o)])
    first = np.repeat(start, length)
    n = np.repeat(length, length)
    pos = np.arange(len(o)) - first
    pair = first + n - 1 - pos
    enough = (n >= 4) & (np.abs(score[o] - score[o[pair]]) > 1e-6)
    labels = np.zeros(len(o), np.int8)
    labels[o[enough & (pos < n // 2)]] = -1
    labels[o[enough & (pos >= n - n // 2)]] = 1
    stratum = np.empty(len(o), dtype=np.int32)
    stratum[o] = first
    return labels, stratum


def eval_block(ds, date, tag):
    import json
    from types import SimpleNamespace

    bank = bank_path(ds, date)
    q = np.memmap(ART / "queries" / f"{ds}-{date}.bin", dtype="<u8", mode="r").reshape(
        -1, 15
    )
    info = json.loads((bank / "info.json").read_text())
    t = SimpleNamespace(
        q=q,
        events=np.memmap(bank / "events.bin", "<u4", "r").reshape(len(q), 5, 4),
        mask=(np.arange(1, 6) < q[:, 2, None]) & (np.arange(5) > 0),
        weight=info["issued"] / len(q),
    )
    x, ids, truth = arrays_at(ds, date)
    c = np.load(bank / "conditional.npy", mmap_mode="r")
    if not (bank / "signatures.bin").exists():
        subprocess.run([binary("signatures"), bank], check=True)
    sig = np.memmap(bank / "signatures.bin", dtype="<u8", mode="r").reshape(-1, 2)
    ev = t.events
    valid = t.mask & (ev[:, :, 3] > 0)
    rid = np.maximum(0, ev[:, :, 3].astype(np.int64) - 1)
    base = ev[:, :, 0]
    routed = ev[:, :, 2]
    h = (routed > 0).astype(np.int8) - (base > 0).astype(np.int8)
    d = DIS[routed] - DIS[base]
    result = {}
    specs = [("plugin", x[:, 7] + 2.5 * x[:, 8]), ("fitted", c[:, 2] + 2.5 * c[:, 3])]
    for rule, score in specs:
        for kind in [
            "anchor",
            "identical_row",
            "anchor_turnover",
            "identical_row_turnover",
        ]:
            side, stratum = sides(x, ids, sig, score, kind)
            arrays = []
            cost = []
            for k in [-1, 1]:
                selected = side == k
                mask = valid & (side[rid] == k)
                arrays.extend(
                    [mask.sum(axis=1), (mask * h).sum(axis=1), (mask * d).sum(axis=1)]
                )
                cost.append(np.sum(ids[selected, 3], dtype=float) * t.weight)
            considered = valid & (side[rid] != 0)
            session = np.nonzero(considered)[0]
            high = (side[rid[considered]] == 1).astype(float)
            _, grp = np.unique(stratum[rid[considered]], return_inverse=True)
            n = np.bincount(grp)
            p = np.bincount(grp, weights=high) / n
            xc = high - p[grp]
            residuals = [xc * xc]
            for outcome in [h[considered], d[considered]]:
                mean = np.bincount(grp, weights=outcome) / n
                residuals.append(xc * (outcome - mean[grp]))
            within = np.column_stack(
                [np.bincount(session, weights=v, minlength=len(t.q)) for v in residuals]
            )
            overlap = (p > 0) & (p < 1)
            result[rule, kind] = (
                np.column_stack(arrays),
                cost,
                within,
                int(overlap.sum()),
                int(n[overlap].sum()),
            )
    return t.q[:, 1], t.weight, result


def mechanism(ds, dates, tag):
    blocks = [eval_block(ds, date, tag) for date in dates]
    _, cluster = np.unique(np.concatenate([x[0] for x in blocks]), return_inverse=True)
    rows = []
    for rule, match in blocks[0][2]:
        vals = np.concatenate([x[1] * x[2][rule, match][0] for x in blocks])
        mass = np.sum([x[2][rule, match][1] for x in blocks], axis=0)
        a = np.stack([np.bincount(cluster, weights=v) for v in vals.T])
        active = (a[0] + a[3]) > 0
        g = active.sum()
        a = a[:, active]
        n0, n1 = a[0].sum(), a[3].sum()
        if not n0 or not n1:
            continue

        def contrast(k):
            lo, hi = a[k].sum() / n0, a[3 + k].sum() / n1
            influence = (a[3 + k] - hi * a[3]) / n1 - (a[k] - lo * a[0]) / n0
            se = np.sqrt(g / (g - 1)) * np.linalg.norm(influence)
            return lo, hi, hi - lo, hi - lo - 1.96 * se, hi - lo + 1.96 * se

        lo, hi, delta, lower, upper = contrast(1)
        dl, dh, dd, dlo, dhi = contrast(2)
        sample_n = sum(
            int((x[2][rule, match][0][:, 0] + x[2][rule, match][0][:, 3]).sum())
            for x in blocks
        )
        within = np.concatenate([v[1] * v[2][rule, match][2] for v in blocks])
        den, ht, dt = np.array([np.bincount(cluster, weights=v) for v in within.T])
        wc = (den > 0).sum()

        def within_effect(a):
            if wc < 2:
                return np.nan, np.nan, np.nan
            beta = a.sum() / den.sum()
            se = np.sqrt(wc / (wc - 1)) * np.linalg.norm(a - beta * den) / den.sum()
            return beta, beta - 1.96 * se, beta + 1.96 * se

        bh, bhl, bhu = within_effect(ht)
        bd, bdl, bdu = within_effect(dt)
        rows.append(
            dict(
                dataset=ds,
                predictor=rule,
                matching=match,
                sample_activations=sample_n,
                matched_clusters=int(g),
                low_reach=n0 / mass[0],
                high_reach=n1 / mass[1],
                low_net_hit=lo,
                high_net_hit=hi,
                difference=delta,
                lo95=lower,
                hi95=upper,
                low_net_ndcg=dl,
                high_net_ndcg=dh,
                ndcg_difference=dd,
                ndcg_lo95=dlo,
                ndcg_hi95=dhi,
                supported_strata=sum(v[2][rule, match][3] for v in blocks),
                within_events=sum(v[2][rule, match][4] for v in blocks),
                within_users=int(wc),
                within_hit=bh,
                within_hit_lo95=bhl,
                within_hit_hi95=bhu,
                within_ndcg=bd,
                within_ndcg_lo95=bdl,
                within_ndcg_hi95=bdu,
            )
        )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("--discovery", action="store_true")
    a = p.parse_args()
    dates = (
        old_origins(a.dataset)[-3:]
        if a.discovery
        else (OTTO if a.dataset == "otto" else NEWS)
    )
    rows = mechanism(a.dataset, dates, "sweep" if a.discovery else "test")
    write(HERE / "results" / (a.dataset + "-mechanism.csv"), rows)
    print(
        [
            (r["predictor"], r["matching"], r["sample_activations"], r["difference"])
            for r in rows
        ]
    )
