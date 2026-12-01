"""Mix a signed-value or simple packet with exact fallback, using only refresh-time information."""

import argparse
import json
import subprocess
import numpy as np
from data import ART, HERE
from study import binary, bank_path
from trial import Trial
from selection import CAL, locked
from external import TEST as OTTO
from news import TEST as NEWS
from inference import DIS, MARGINS, Z, write


def get_wire_state(ds, date, tag):
    t = Trial(ds, date, tag)
    roles = locked(ds)
    labels = [
        "simple",
        "value",
        "secondary_simple",
        "secondary_value",
        "half_simple",
        "half_value",
        "history",
    ]
    (t.dir / "indices.txt").write_text(
        "\n".join(str(t.index[roles[k]]) for k in labels) + "\n"
    )
    subprocess.run(
        [
            binary("wire_state"),
            bank_path(ds, date),
            ART / "queries" / f"{ds}-{date}.bin",
            t.dir,
            t.dir / "indices.txt",
        ],
        check=True,
    )
    risk = np.memmap(t.dir / "risk-indices.bin", "<f4", "r").reshape(
        len(labels), len(t.a), 5
    )
    flips = np.memmap(t.dir / "changes-indices.bin", "u1", "r").reshape(
        len(labels), len(t.q), 5, 3
    )
    for j, l in enumerate(labels):
        assert np.array_equal(
            flips[j, :, :, 2][t.mask], t.ranks[t.index[roles[l]]][t.mask]
        )
    return t, dict(zip(labels, risk)), dict(zip(labels, flips))


def nonce(query):
    # Deterministic, pseudorandom odd-multiplication mixer of IDs visible at refresh.
    with np.errstate(over="ignore"):
        u = (
            query[:, 1] * np.uint64(0x9E3779B97F4A7C15)
            ^ query[:, 9]
            ^ query[:, 3] * np.uint64(73244475)
        )
        u = (u ^ (u >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
        u = (u ^ (u >> 27)) * np.uint64(0x94D049BB133111EB)
        u = u ^ (u >> 31)
    return (u >> 11).astype(float) / (2.0**53)


def arrays(ds, dates, tag):
    roles = locked(ds)
    blocks = []
    changes = []
    for date in dates:
        t, risk, flip = get_wire_state(ds, date, tag)
        rnd = nonce(t.q)
        exact = t.bytes[t.index[roles["exact"]], t.groups].astype(float)
        ref = t.events[..., 1]
        event_count = t.mask.sum(axis=1)
        cand = {}
        for label in ["simple", "value", "history"]:
            idx = t.index[roles[label]]
            r = t.ranks[idx]
            w = t.bytes[idx, t.groups].astype(float)
            loss = (
                np.column_stack(
                    [
                        ((ref > 0).astype(np.int8) - (r > 0)) * t.mask,
                        (DIS[ref] - DIS[r]) * t.mask,
                    ]
                )
                .reshape(len(r), 2, 5)
                .sum(axis=2)
            )
            b = risk[label][t.groups]
            # The diagnostic is valid for prefix selectors; independent legacy encodings explicitly fall back to random gating.
            predicted = np.maximum(b[:, 1], 0) + 2.5 * np.maximum(b[:, 2], 0)
            issued_saving = exact - w
            denominator = np.maximum(issued_saving, 1)
            cand[label] = (
                loss,
                w,
                {
                    "random": rnd,
                    "reach": np.where(
                        (b[:, 4] == 0) & (issued_saving > 0),
                        b[:, 0] / denominator,
                        np.inf,
                    ),
                    "signed": np.where(
                        (b[:, 4] == 0) & (issued_saving > 0),
                        predicted / denominator,
                        np.inf,
                    ),
                },
            )
        blocks.append((t.q[:, 1], t.weight, event_count, exact, cand))
        for label, f in flip.items():
            target = t.ranks[t.index[roles[label]]]
            hitloss = (ref > 0).astype(np.int8) - (target > 0)
            dcgloss = DIS[ref] - DIS[target]
            for state, mask in [
                ("any", t.mask),
                ("slate_changed", t.mask & (f[:, :, 1] > 0)),
                ("row_removed", t.mask & (f[:, :, 0] == 1)),
                ("row_added", t.mask & (f[:, :, 0] == 2)),
                ("row_modified", t.mask & (f[:, :, 0] == 3)),
            ]:
                n = mask.sum()
                changes.append(
                    dict(
                        dataset=ds,
                        stage=tag,
                        origin=date,
                        policy=label,
                        condition=state,
                        events=int(n),
                        base_events=int(t.mask.sum()),
                        hit_loss_sum=int(hitloss[mask].sum()),
                        dcg_loss_sum=dcgloss[mask].sum(),
                        sampling_weight=t.weight,
                    )
                )
    write(HERE / "results" / f"{ds}-{tag}-disagreements.csv", changes)
    return blocks


def stats(blocks, label, gate, threshold):
    all_uid = np.concatenate([b[0] for b in blocks])
    _, ix = np.unique(all_uid, return_inverse=True)
    data = []
    for uid, sw, n, exact, c in blocks:
        loss, w, g = c[label]
        choose = g[gate] <= threshold
        data.append(
            sw
            * np.column_stack(
                [
                    n,
                    np.ones(len(n)),
                    choose * loss[:, 0],
                    choose * loss[:, 1],
                    np.where(choose, w, exact),
                    choose,
                ]
            )
        )
    v = np.concatenate(data)
    sums = np.column_stack([np.bincount(ix, weights=a) for a in v.T])
    values = []
    for j in (2, 3, 4, 5):
        den = sums[:, 0 if j < 4 else 1]
        num = sums[:, j]
        mean = num.sum() / den.sum()
        active = den > 0
        g = active.sum()
        se = np.sqrt(g / (g - 1)) * np.linalg.norm(num - mean * den) / den.sum()
        values.extend([mean, se])
    h, hs, d, ds, w, ws, rate, _ = values
    return dict(
        loss_hit=h,
        hit_upper=h + Z * hs,
        loss_ndcg=d,
        ndcg_upper=d + Z * ds,
        wire=w,
        wire_se=ws,
        cheap_rate=rate,
        qualifies=h + Z * hs <= MARGINS[0] + 1e-12 and d + Z * ds <= MARGINS[1] + 1e-12,
    )


def calibrate(ds):
    blocks = arrays(ds, CAL[ds], "verify-cal")
    result = []
    for label in ["simple", "value", "history"]:
        for gate in ["random", "reach", "signed"]:
            vals = np.concatenate([b[4][label][2][gate] for b in blocks])
            finite = vals[np.isfinite(vals)]
            thresholds = (
                np.r_[-1.0, np.quantile(finite, np.linspace(0, 1, 31))]
                if len(finite)
                else [-1.0]
            )
            for guarding in ["pooled", "every_block"]:
                rows = []
                for q in thresholds:
                    s = stats(blocks, label, gate, q)
                    valid = (
                        s["qualifies"]
                        if guarding == "pooled"
                        else all(
                            stats([b], label, gate, q)["qualifies"] for b in blocks
                        )
                    )
                    if valid:
                        rows.append((s["wire"], float(q)))
                result.append([label, gate, guarding, min(rows)[1]])
    (HERE / f"guard-{ds}.json").write_text(json.dumps(result, indent=2) + "\n")


def confirm(ds):
    blocks = arrays(ds, OTTO if ds == "otto" else NEWS, "test")
    results = []
    for label, gate, guarding, q in json.loads((HERE / f"guard-{ds}.json").read_text()):
        results.append(
            dict(
                dataset=ds,
                base=label,
                gate=gate,
                calibration=guarding,
                threshold=q,
                **stats(blocks, label, gate, q),
            )
        )
    write(HERE / "results" / f"{ds}-guards.csv", results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["calibrate", "confirm"])
    p.add_argument("ds")
    a = p.parse_args()
    (calibrate if a.stage == "calibrate" else confirm)(a.ds)
