"""Prepare OTTO click episodes and make refresh cohorts without conditioning on a future click."""

from array import array
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ART = ROOT / "artifacts/successor-row-value"
PREVIOUS = ROOT / "artifacts/on-device-candidate-budget"
OLD = ROOT / "agents/on-device-candidate-budget"
# Shared protocol modules live in the earlier study. The current study's checks and evidence take precedence.
if str(OLD) not in sys.path:
    sys.path.append(str(OLD))
DAY = 86_400_000
HORIZON = 5
GAP = 30 * 60 * 1000
HASHES = {
    "train": "ae11a23676ba29eeeb6e1348b81e353c530da3bc059353cad67247e9616acb2f",
    "test": "a8ffe611cbfa3d761e23b445cfa78c565ad03d1e9bdba5e363537ea4a637dbf5",
}
URL = "https://www.kaggle.com/api/v1/datasets/download/otto/recsys-dataset/otto-recsys-{}.jsonl"


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def ms(utc):
    return int(np.datetime64(utc, "ms").astype("i8"))


def iso(value):
    return datetime.fromtimestamp(value / 1000, timezone.utc).isoformat()


def episodes(events):
    """Split click-only histories at 30 min. Truncate an episode at its first ambiguous millisecond."""
    times, items = [], []
    last = None
    ambiguous = False
    for e in events:
        if e["type"] != "clicks":
            continue
        t, item = e["ts"], e["aid"]
        if last is not None and t < last:
            raise ValueError("publisher events out of order")
        if last is not None and t - last > GAP:
            if times:
                yield times, items
            times, items, ambiguous = [], [], False
        if not ambiguous:
            if times and t == times[-1]:
                if items[-1] != item:
                    times.pop()
                    items.pop()
                    ambiguous = True
            else:
                times.append(t)
                items.append(item)
        last = t
    if times:
        yield times, items


def prepare(part):
    archive = ART / "raw" / f"otto-{part}.zip"
    sha = digest(archive)
    if part in HASHES and sha != HASHES[part]:
        raise ValueError(f"wrong {part} archive {sha}")
    out = ART / f"otto-{part}"
    out.mkdir(exist_ok=True, parents=True)
    counts = {
        "publisher_sessions": 0,
        "click_episodes": 0,
        "clicks": 0,
        "singletons": 0,
    }
    with tempfile.TemporaryDirectory(dir=out) as temp:
        temp = Path(temp)
        names = ["user", "offsets", "time", "item"]
        types = ["q", "q", "q", "I"]
        buffers = [array(t) for t in types]
        buffers[1].append(0)

        def flush():
            for name, buf in zip(names, buffers):
                with (temp / (name + ".bin")).open("ab") as f:
                    buf.tofile(f)
                del buf[:]

        with ZipFile(archive) as z, z.open(f"otto-recsys-{part}.jsonl") as stream:
            for line in stream:
                record = json.loads(line)
                counts["publisher_sessions"] += 1
                for times, items in episodes(record["events"]):
                    counts["click_episodes"] += 1
                    counts["clicks"] += len(items)
                    counts["singletons"] += int(len(items) == 1)
                    buffers[0].append(record["session"])
                    buffers[1].append(counts["clicks"])
                    buffers[2].extend(times)
                    buffers[3].extend(items)
                if len(buffers[2]) >= 1_000_000:
                    flush()
            flush()
        for name, dtype in zip(names, ["<i8", "<i8", "<i8", "<u4"]):
            src = np.memmap(temp / (name + ".bin"), mode="r", dtype=dtype)
            dest = np.lib.format.open_memmap(
                temp / (name + ".npy"), mode="w+", dtype=dtype, shape=src.shape
            )
            for start in range(0, len(src), 2_000_000):
                dest[start : start + 2_000_000] = src[start : start + 2_000_000]
            del dest, src
            os.replace(temp / (name + ".npy"), out / (name + ".npy"))
    time = np.load(out / "time.npy", mmap_mode="r")
    info = {
        **counts,
        "first": iso(int(time.min())),
        "last": iso(int(time.max())),
        "sha256": sha,
        "url": URL.format(part),
    }
    (out / "data.json").write_text(json.dumps(info, indent=2) + "\n")
    print(part, info, flush=True)


def arrays(dataset, part="train"):
    path = (
        ART / f"{dataset}-{part}"
        if dataset in ("otto", "adressa")
        else PREVIOUS / dataset
    )
    return [
        np.load(path / f"{name}.npy", mmap_mode="r")
        for name in ["offsets", "time", "item", "user"]
    ]


def make_queries(dataset, part, start, hours, dest, limit=0, seed=5721):
    off, times, items, users = arrays(dataset, part)
    origin = ms(start)
    end = origin + hours * 3_600_000
    starts = times[off[:-1]]
    ids = np.flatnonzero((starts >= origin) & (starts < end))
    issued = len(ids)
    if limit and issued > limit:
        ids = np.sort(
            np.random.default_rng(seed + origin // DAY).choice(
                ids, limit, replace=False
            )
        )
    steps = np.arange(HORIZON + 1)
    pos = np.minimum(off[ids, None] + steps, off[ids + 1, None] - 1)
    lens = ((steps < (off[ids + 1] - off[ids])[:, None]) & (times[pos] < end)).sum(
        axis=1
    )
    pos = np.minimum(pos, off[ids, None] + lens[:, None] - 1)
    query = np.column_stack((ids, users[ids], lens, items[pos], times[pos])).astype(
        "<u8"
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    query.tofile(dest)
    info = {
        "dataset": dataset,
        "part": part,
        "start": start,
        "hours": hours,
        "issued": issued,
        "sample": len(ids),
        "seed": seed,
        "singletons_in_sample": int((lens == 1).sum()),
        "fresh_predictions": int(np.maximum(lens - 2, 0).sum()),
        "query_sha256": digest(dest),
    }
    dest.with_suffix(".json").write_text(json.dumps(info, indent=2) + "\n")
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("part", choices=["train", "test"])
    prepare(p.parse_args().part)
