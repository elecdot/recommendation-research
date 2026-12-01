"""Convert the public event archives into time-ordered sessions for cache replay."""
import argparse
from array import array
import csv
from datetime import date
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ART = ROOT / "artifacts/on-device-candidate-budget"
DAY = 86_400_000
SOURCES = {
    "yoochoose": ("yoochoose-clicks.zip", "https://zenodo.org/records/7412233/files/yoochoose-clicks.dat.zip"),
    "retailrocket": ("retailrocket.zip", "https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/events.csv"),
    "globo": ("globo.zip", "https://www.kaggle.com/api/v1/datasets/download/gspmoreira/news-portal-user-interactions-by-globocom"),
}
HASHES = {
    "yoochoose": "0b7fe252a8fb9327d7063a43f0e993bcdaf130a81c52a188ccd19e99f9c9d839",
    "globo": "032d4727ab6c6d459f46e5a5ce6684c4fc392c9d47b348b1f04cd72d8affa245",
    "retailrocket": "b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191",
}
EPOCH = date(1970, 1, 1)


def read_events(dataset, archive):
    sid, uid, times, items = array("q"), array("q"), array("q"), array("I")
    with ZipFile(archive) as z:
        if dataset == "yoochoose":
            member, = [n for n in z.namelist() if n.endswith("yoochoose-clicks.dat")]
            dates = {}
            with z.open(member) as f:
                for line in f:
                    s, t, item, _ = line.split(b",", 3)
                    day = t[:10]
                    if day < b"2014-08-01":
                        continue
                    if day not in dates:
                        dates[day] = (date.fromisoformat(day.decode()) - EPOCH).days * DAY
                    ms = ((int(t[11:13]) * 60 + int(t[14:16])) * 60 + int(t[17:19])) * 1000
                    sid.append(int(s))
                    times.append(dates[day] + ms + int(t[20:23]))
                    items.append(int(item))
        elif dataset == "retailrocket":
            with z.open("events.csv") as f:
                next(f)
                for line in f:
                    t, u, action, item, _ = line.split(b",", 4)
                    if action == b"view":
                        sid.append(int(u))
                        times.append(int(t))
                        items.append(int(item))
        else:
            for member in sorted(n for n in z.namelist() if "/clicks_hour_" in n):
                with z.open(member) as f:
                    rows = csv.reader(io.TextIOWrapper(f))
                    next(rows)
                    for u, s, _, _, item, t, *_ in rows:
                        sid.append(int(s))
                        uid.append(int(u))
                        times.append(int(t))
                        items.append(int(item))
    return [np.asarray(a) for a in (sid, uid, times, items)]


def prepare(dataset):
    name, url = SOURCES[dataset]
    archive = ART / "raw" / name
    with archive.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if dataset in HASHES and digest != HASHES[dataset]:
        raise ValueError(f"Unexpected archive for {dataset}: {digest}")
    sid, uid, times, items = read_events(dataset, archive)
    order = np.lexsort((items, times, sid))
    times, items, owners = times[order], items[order], sid[order]
    user = uid[order] if len(uid) else owners
    changes = owners[1:] != owners[:-1]
    if dataset == "retailrocket":
        changes |= np.diff(times) > 30 * 60 * 1000
    starts = np.r_[0, 1 + np.flatnonzero(changes)]
    lengths = np.diff(np.r_[starts, len(times)])
    same_time = np.r_[False, (np.diff(times) == 0) & ~changes]
    conflicting = same_time & (items != np.roll(items, 1))
    first_tie = np.minimum.reduceat(np.where(conflicting, times, np.iinfo(np.int64).max), starts)
    tied_sessions = first_tie != np.iinfo(np.int64).max
    before_tie = times < np.repeat(first_tie, lengths)
    keep = before_tie & ~same_time
    kept_lengths = np.add.reduceat(keep.astype(np.int32), starts)
    valid = kept_lengths > 0
    result = ART / dataset
    result.mkdir(exist_ok=True)
    offsets = np.r_[0, np.cumsum(kept_lengths[valid])]
    kept_times, kept_items = times[keep], items[keep]
    for key, values in {"offsets": offsets, "user": user[starts[valid]], "time": kept_times, "item": kept_items}.items():
        np.save(result / f"{key}.npy", values)
    summary = dict(dataset=dataset, source=url, archive_sha256=digest, input_events=len(times),
                   sessions_before_filter=len(starts), ambiguous_sessions=int(tied_sessions.sum()),
                   events_from_first_ambiguity=int((~before_tie).sum()), sessions=len(offsets)-1,
                   events=len(kept_items), items=len(np.unique(kept_items)),
                   first_utc=str(np.datetime64(int(kept_times.min()), "ms")),
                   last_utc=str(np.datetime64(int(kept_times.max()), "ms")))
    (result / "prepared.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("datasets", choices=list(SOURCES), nargs="+")
    for dataset in p.parse_args().datasets:
        prepare(dataset)
