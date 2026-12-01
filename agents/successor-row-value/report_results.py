"""Audit and summarize both external tests without retuning packet selection."""

import argparse
import numpy as np
from scipy.stats import norm
from data import ART, HERE
from external import TEST as OTTO
from news import TEST as NEWS
from selection import locked, SIMPLE, VALUE
from trial import parse
from inference import DIS, Paired, MARGINS, Z, REF, write


def decision_status(r, h, d, z=Z):
    if (
        r["loss_hit"] + z * r["hit_se"] <= h + 1e-12
        and r["loss_ndcg"] + z * r["ndcg_se"] <= d + 1e-12
    ):
        return "qualifies"
    if r["loss_hit"] - z * r["hit_se"] > h or r["loss_ndcg"] - z * r["ndcg_se"] > d:
        return "exceeds"
    return "unresolved"


def report(ds, dates):
    roles = locked(ds)
    p = Paired(ds, dates, "test")
    records = {}
    daily = []
    strata = []
    for name in p.names:
        r = p.stats(name)
        assert max(t.bytes[t.index[name]].max() for t in p.trials) <= 1004
        assert abs(r["immediate"] - p.stats(REF)["immediate"]) < 1e-12
        records[name] = r
    for t in p.trials:
        exact = roles["exact"]
        assert np.array_equal(t.ranks[t.index[REF]], t.ranks[t.index[exact]])
        assert t.man["physical_replay"]
        for role in [
            "reference",
            "exact",
            "simple",
            "value",
            "secondary_simple",
            "secondary_value",
            "history",
        ]:
            i = t.index[roles[role]]
            mask = t.mask
            ranks = t.ranks[i]
            ref = t.ranks[t.index[REF]]
            daily.append(
                dict(
                    dataset=ds,
                    origin=t.man["start"],
                    role=role,
                    n_sample=len(t.q),
                    issued=t.man["issued"],
                    fresh_events=int(mask.sum()),
                    singletons=int((t.q[:, 2] == 1).sum()),
                    no_fresh=int((t.q[:, 2] < 3).sum()),
                    hit=(ranks[mask] > 0).mean(),
                    ndcg=DIS[ranks[mask]].mean(),
                    bytes=t.bytes[i, t.groups].mean(),
                    loss_hit=(
                        (ref[mask] > 0).astype(np.int8) - (ranks[mask] > 0)
                    ).mean(),
                    loss_ndcg=(DIS[ref[mask]] - DIS[ranks[mask]]).mean(),
                )
            )
    # Contributions and costs by observed session properties are descriptive. They never enter encoding.
    for role in [
        "reference",
        "exact",
        "simple",
        "value",
        "secondary_simple",
        "secondary_value",
    ]:
        sums = {}
        for t in p.trials:
            i = t.index[roles[role]]
            r = t.ranks[i]
            ref = t.ranks[t.index[REF]]
            ids = t.q[:, 3:9]
            metadata = np.memmap(
                ART / "banks" / f"{ds}-{t.man['start']}" / "rows.bin",
                dtype="<u4",
                mode="r",
            ).reshape(-1, 4)
            row = t.events[..., 3]
            old = (row > 0) & (metadata[np.maximum(0, row.astype(np.int64) - 1), 2] > 0)
            repeat = np.stack(
                [np.any(ids[:, :j] == ids[:, j, None], axis=1) for j in range(1, 6)],
                axis=1,
            )
            for group, mask in [
                ("fresh", t.mask),
                ("new_source", t.mask & (row > 0) & ~old),
                ("incumbent_source", t.mask & old),
                ("no_row", t.mask & (row == 0)),
                ("new_target", t.mask & ~repeat),
                ("repeat_target", t.mask & repeat),
                *[(f"age_{j}", t.mask & (np.arange(5) == j)) for j in range(1, 5)],
            ]:
                a = sums.setdefault(group, np.zeros(5))
                vr = r[mask]
                rr = ref[mask]
                a += t.weight * np.array(
                    [
                        mask.sum(),
                        (vr > 0).sum(),
                        (rr > 0).sum(),
                        DIS[vr].sum(),
                        DIS[rr].sum(),
                    ]
                )
            for group, mask in [
                ("singleton_price", t.q[:, 2] == 1),
                ("no_fresh_price", t.q[:, 2] < 3),
                ("fresh_price", t.q[:, 2] >= 3),
            ]:
                a = sums.setdefault(group, np.zeros(5))
                a += t.weight * np.array(
                    [
                        mask.sum(),
                        t.bytes[i, t.groups[mask]].sum(),
                        t.bytes[t.index[REF], t.groups[mask]].sum(),
                        0,
                        0,
                    ]
                )
        for group, a in sums.items():
            if not a[0]:
                continue
            strata.append(
                dict(
                    dataset=ds,
                    role=role,
                    group=group,
                    weighted_count=a[0],
                    candidate=a[1] / a[0],
                    reference=a[2] / a[0],
                    difference=(a[1] - a[2]) / a[0],
                    ndcg_difference=(a[3] - a[4]) / a[0],
                )
            )
    results = []
    for role, name in roles.items():
        r = records[name]
        results.append(
            {"dataset": ds, "role": role, "status": decision_status(r, *MARGINS), **r}
        )
    pairs = []
    for a, b in [
        ("value", "simple"),
        ("value", "exact"),
        ("simple", "exact"),
        ("secondary_value", "secondary_simple"),
        ("secondary_value", "reference"),
        ("secondary_simple", "reference"),
        ("value", "matched_simple"),
        ("value", "learned"),
        ("old_value", "reference"),
        ("old_simple", "reference"),
    ]:
        r = p.stats(roles[a], roles[b])
        pairs.append({"dataset": ds, "a": a, "b": b, **r})
    # Oracle envelope over the limited list of pre-frozen nominees, with simultaneous quality bounds.
    frontier = []
    z = norm.ppf(1 - 0.05 / (2 * len(records)))
    for refrole in ["reference", "strong_reference"]:
        ref = roles[refrole]
        rr = records if ref == REF else {n: p.stats(n, ref) for n in p.names}
        for h in [0, 0.001, 0.0025, 0.005, 0.01]:
            for d in [0, 0.0005, 0.001, 0.002, 0.003]:
                for family, methods in [("simple", SIMPLE), ("value", VALUE)]:
                    pool = [
                        r
                        for n, r in rr.items()
                        if (parse(n).method in methods or n in [ref, roles["exact"]])
                        and decision_status(r, h, d, z) == "qualifies"
                    ]
                    best = min(pool, key=lambda v: v["bytes"])
                    frontier.append(
                        dict(
                            dataset=ds,
                            reference=refrole,
                            family=family,
                            hit_margin=h,
                            ndcg_margin=d,
                            name=best["name"],
                            bytes=best["bytes"],
                            loss_hit=best["loss_hit"],
                            loss_ndcg=best["loss_ndcg"],
                            z=z,
                        )
                    )
    for name, rows in [
        ("policies", results),
        ("paired", pairs),
        ("origins", daily),
        ("strata", strata),
        ("frontier", frontier),
    ]:
        write(HERE / "results" / f"{ds}-{name}.csv", rows)
    print(
        ds,
        "primary",
        [
            (
                k,
                records[roles[k]]["bytes"],
                records[roles[k]]["hit_upper"],
                records[roles[k]]["ndcg_upper"],
            )
            for k in ["simple", "value"]
        ],
        flush=True,
    )


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("dataset")
    ds = a.parse_args().dataset
    report(ds, OTTO if ds == "otto" else NEWS)
