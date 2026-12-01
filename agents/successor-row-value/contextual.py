"""Context-conditioned historical value with a matched transition-mass competitor."""

import argparse
import json
import subprocess
import numpy as np
from data import ART, HERE, DAY
from models import directory, training_chunks
from study import bank_path, binary
from learn import SCORES
from trial import Policy, parse, evaluate
from inference import REF, Paired, write
from selection import CAL, locked
from external import TEST as OTTO
from news import TEST as NEWS

SHRINK = (8, 64)


def history(ds, model_date, part):
    model = directory(ds, model_date)
    dest = model / "prefix-history.bin"
    if dest.exists():
        return dest
    info = json.loads((model / "model.json").read_text())
    cutoff = info["cutoff_ms"]
    chunks = []
    for it, t, lens in training_chunks(ds, info["start_ms"], cutoff, part=part):
        start = np.r_[0, np.cumsum(lens)[:-1]]
        ok = lens >= 3
        start = start[ok]
        n = np.minimum(lens[ok], 6)
        if not len(n):
            continue
        ix = start[:, None] + np.minimum(np.arange(6), n[:, None] - 1)
        arr = np.empty((len(n), 8), "<u4")
        arr[:, :6] = it[ix]
        arr[:, 6] = n
        arr[:, 7] = (
            np.exp2((t[start] - cutoff) / (info["half_life"] * DAY))
            .astype("<f4")
            .view("<u4")
        )
        chunks.append(arr)
    records = np.concatenate(chunks)
    order = np.argsort(records[:, 0], kind="stable")
    tmp = dest.with_suffix(".tmp")
    records[order].tofile(tmp)
    tmp.replace(dest)
    return dest


def contextualize(ds, date, kappa):
    b = bank_path(ds, date)
    info = json.loads((b / "info.json").read_text())
    hist = history(
        ds, info["model_origin"], "all" if ds == "adressa" and date in NEWS else "train"
    )
    if not (b / "context.bin").exists():
        subprocess.run([binary("context"), b, hist], check=True)
    dest = ART / "context-input" / f"{ds}-{date}-{kappa}"
    dest.mkdir(parents=True, exist_ok=True)
    for n in [
        "rows.bin",
        "bank.bin",
        "features.bin",
        "anchors.bin",
        "small-ranks.bin",
        "events.bin",
        "groups.bin",
        "level-ranks.bin",
        "info.json",
        "ref.tsv",
    ]:
        f = dest / n
        if not f.exists():
            f.symlink_to(b / n)
    count = np.memmap(b / "context.bin", "<f4", "r").reshape(-1, 25)
    old = np.memmap(b / "level-features.bin", "<f4", "r").reshape(-1, 8, 4)
    scores = np.load(b / "scores.npy", mmap_mode="r")
    features = np.memmap(b / "features.bin", "<f4", "r").reshape(-1, 18)
    with (
        (dest / "level-features.bin").open("wb") as lf,
        (dest / "scores.bin").open("wb") as sf,
    ):
        for off in range(0, len(old), 40000):
            part = slice(off, off + 40000)
            t = count[part]
            v = old[part].copy()
            s = np.array(scores[part])
            v[:, :, :3] = (t[:, 1:].reshape(-1, 8, 3) + kappa * v[:, :, :3]) / (
                t[:, :1, None] + kappa
            )
            x = features[part]
            idx = np.arange(len(x))
            last = x[:, 13].astype(int) - 1
            f = v[idx, last]
            s[:, SCORES.index("plug")] = x[:, 0] * (
                np.maximum(f[:, 0], 0) + 2.5 * np.maximum(f[:, 1], 0)
            )
            s[:, SCORES.index("pop")] = x[:, 0] * f[:, 2]
            v.tofile(lf)
            s.tofile(sf)
    return dest


def grid(ds):
    raw = [parse(REF), Policy("canonical", "exact")]
    for method in ["plug", "pairmass"]:
        for scope in [0, 1]:
            for prefix in ["", "layer-"]:
                for cap in [256, 384, 480, 600, 768, 896, 1004]:
                    raw.append(Policy(method, prefix + "cap", scope, cap))
                for mass in [0.75, 0.9, 0.95, 0.98, 0.995]:
                    raw.append(Policy(method, prefix + "mass", scope, rule=mass))
                for risk in [
                    0.0005,
                    0.001,
                    0.002,
                    0.003,
                    0.005,
                    0.008,
                    0.012,
                    0.02,
                    0.04,
                ]:
                    raw.append(Policy(method, prefix + "risk", scope, rule=risk))
    raw.extend(parse(locked(ds)[k]) for k in ["simple", "value"])
    return list({p.name: p for p in raw}.values())


def calibrate(ds):
    rows = []
    for k in SHRINK:
        for date in CAL[ds]:
            dest = contextualize(ds, date, k)
            evaluate(ds, date, grid(ds), f"context-dev-{k}", bank_override=dest)
        p = Paired(ds, CAL[ds], f"context-dev-{k}")
        rows.extend([dict(k=k, **p.stats(name)) for name in p.names])
    decisions = {}
    for role, method in [("probability", "pairmass"), ("utility", "plug")]:
        eligible = [
            r
            for r in rows
            if parse(r["name"]).method in [method, "canonical"] and r["pass_both"]
        ]
        r = min(eligible, key=lambda z: (z["bytes"], -z["ndcg"], -z["hit"]))
        decisions[role] = [r["k"], r["name"]]
    for role in ["simple", "value"]:
        decisions["matched_" + role] = [8, locked(ds)[role]]
    (HERE / f"context-{ds}.json").write_text(json.dumps(decisions, indent=2) + "\n")
    print(ds, decisions, flush=True)


def confirm(ds):
    decisions = json.loads((HERE / f"context-{ds}.json").read_text())
    dates = OTTO if ds == "otto" else NEWS
    results = []
    for k in sorted({p[0] for p in decisions.values()}):
        names = {n for z, n in decisions.values() if z == k} | {REF}
        for date in dates:
            dest = contextualize(ds, date, k)
            evaluate(
                ds,
                date,
                [parse(n) for n in sorted(names)],
                f"context-test-{k}",
                True,
                bank_override=dest,
            )
        p = Paired(ds, dates, f"context-test-{k}")
        for role, (z, name) in decisions.items():
            if z == k:
                results.append(dict(dataset=ds, role=role, shrink=k, **p.stats(name)))
    write(HERE / "results" / f"{ds}-context.csv", results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["calibrate", "confirm"])
    p.add_argument("ds")
    a = p.parse_args()
    (calibrate if a.stage == "calibrate" else confirm)(a.ds)
