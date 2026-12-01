"""Stream historical counts; preserve the previous study's trained graphs for discovery."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from data import ART, DAY, HERE, OLD, PREVIOUS, arrays, make_queries, ms

sys.path.insert(0, str(OLD))
from snapshots import WINDOWS

WIDTH = 8192


def directory(ds, origin):
    return ART / "models" / f"{ds}-{origin}"


def training_chunks(ds, start, end, block=75000, part="train"):
    off, t, it, uid = arrays(ds, part)
    for a in range(0, len(uid), block):
        b = min(a + block, len(uid))
        begin, last = off[a], off[b]
        lengths = np.diff(off[a : b + 1])
        anchors = t[off[a:b]]
        selected = (anchors >= start) & (anchors < end)
        if not selected.any():
            continue
        times = t[begin:last]
        keep = np.repeat(selected, lengths) & (times < end)
        lens = np.add.reduceat(keep.astype(np.int32), off[a:b] - begin)[selected]
        yield it[begin:last][keep], times[keep], lens


def build(ds, origin, part="train"):
    end = ms(origin)
    days, half = (
        (7, 3.0)
        if ds == "otto"
        else ((3, 0.35) if ds == "adressa" else WINDOWS[ds][:2])
    )
    start = end - days * DAY
    dest = directory(ds, origin)
    dest.mkdir(parents=True, exist_ok=True)
    full = ds in ("otto", "adressa")
    if ds == "otto":
        # Raw OTTO articles are integer labels. Only positive past counts enter the catalog.
        pop = np.zeros(2_000_000, dtype=np.float64)
        for it, t, _ in training_chunks(ds, start, end, part=part):
            if it.max() >= len(pop):
                pop = np.pad(pop, (0, int(it.max()) + 1 - len(pop)))
            np.add.at(pop, it, np.exp2((t - end) / (half * DAY)))
        raw = np.flatnonzero(pop > 0).astype("<u4")
        pop[raw].astype("<f4").tofile(dest / "pop.bin")
        raw.tofile(dest / "raw.bin")
        lookup = np.full(int(raw.max()) + 1, -1, dtype=np.int32)
        lookup[raw] = np.arange(len(raw))
    elif ds == "adressa":
        from collections import defaultdict

        counts = defaultdict(float)
        for it, t, _ in training_chunks(ds, start, end, part=part):
            ids, inv = np.unique(it, return_inverse=True)
            weights = np.bincount(inv, weights=np.exp2((t - end) / (half * DAY)))
            for k, v in zip(ids, weights):
                counts[int(k)] += v
        raw = np.asarray(sorted(counts), dtype="<u4")
        raw.tofile(dest / "raw.bin")
        np.asarray([counts[int(k)] for k in raw], dtype="<f4").tofile(dest / "pop.bin")
    else:
        base = PREVIOUS / "snapshots" / f"{ds}-{origin}"
        raw = np.fromfile(base / "raw.bin", "<u4")
        for path in [base / "raw.bin", base / "pop.bin"]:
            (dest / path.name).write_bytes(path.read_bytes())
    # All pairs for a given source go to one disk partition; RAM scales with the largest partition.
    anchor_count = np.zeros(len(raw))
    n_sessions = 0
    n_events = 0
    pair_type = np.dtype([("s", "<u4"), ("d", "<u4"), ("w", "<f4"), ("k", "<u4")])
    subprocess.run(
        [
            "g++",
            "-std=c++20",
            "-O3",
            str(HERE / "counts.cpp"),
            "-o",
            str(dest / "counts-tool"),
        ],
        check=True,
    )
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        tmp = Path(tmp)

        def dump(src, targets, w, kind):
            if not len(src):
                return
            parts = src // WIDTH
            order = np.argsort(parts, kind="stable")
            parts = parts[order]
            records = np.empty(len(src), dtype=pair_type)
            records["s"] = src[order]
            records["d"] = targets[order]
            records["w"] = w[order]
            records["k"] = kind
            edges = np.r_[0, np.flatnonzero(parts[1:] != parts[:-1]) + 1, len(parts)]
            for i, j in zip(edges[:-1], edges[1:]):
                with (tmp / str(parts[i])).open("ab") as f:
                    records[i:j].tofile(f)

        for it, t, lens in training_chunks(ds, start, end, part=part):
            ids = (
                lookup[it]
                if ds == "otto"
                else np.searchsorted(raw, it).astype(np.int32)
            )
            assert np.array_equal(raw[ids], it)
            w = np.exp2((t - end) / (half * DAY)).astype(np.float32)
            session = np.repeat(np.arange(len(lens), dtype=np.int32), lens)
            roots = np.r_[0, np.cumsum(lens)[:-1]]
            np.add.at(anchor_count, ids[roots], w[roots])
            n_sessions += len(lens)
            n_events += len(it)
            for lag in range(1, 5):
                if full or lag == 1:
                    k = session[lag:] == session[:-lag]
                    a, b, v = ids[:-lag][k], ids[lag:][k], w[lag:][k]
                    dump(a, b, v, lag)
                    if full:
                        nonself = a != b
                        dump(b[nonself], a[nonself], v[nonself], lag + 4)
                active = roots[lens > lag + 1]
                dump(ids[active], ids[active + lag], w[active + lag + 1], 0)
        subprocess.run(
            [
                dest / "counts-tool",
                tmp,
                dest,
                str(len(raw)),
                str(WIDTH),
                str(int(full)),
            ],
            check=True,
        )
    anchor_count.astype("<f4").tofile(dest / "anchors.bin")
    info = {
        "dataset": ds,
        "origin": origin,
        "start_ms": start,
        "cutoff_ms": end,
        "lookback": days,
        "half_life": half,
        "train_sessions": n_sessions,
        "train_clicks": n_events,
        "catalog": len(raw),
        "full": full,
    }
    (dest / "model.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info), flush=True)


def old_origins(ds):
    return [*WINDOWS[ds][3], *WINDOWS[ds][4]]


def queries(ds, origin, part, hours, limit, model_origin=None):
    path = ART / "queries" / f"{ds}-{origin}.bin"
    info = make_queries(ds, part, origin, hours, path, limit)
    info["model_origin"] = model_origin or origin
    path.with_suffix(".json").write_text(json.dumps(info, indent=2) + "\n")
    return path


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("origin", nargs="?")
    a = p.parse_args()
    for origin in [a.origin] if a.origin else old_origins(a.dataset):
        build(a.dataset, origin)
        if a.dataset != "otto":
            queries(a.dataset, origin, "train", WINDOWS[a.dataset][2], 8000)
