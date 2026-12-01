"""Build time-stamped item category observations and attach them as of a query time."""

from array import array
import argparse
from datetime import date
import hashlib
from zipfile import ZipFile

import numpy as np
from prepare import ART, DAY, EPOCH, SOURCES

UNKNOWN = 65535
KEY = np.dtype([("item", "<u4"), ("time", "<i8")])
PROPERTY_HASHES = [
    "c30b04ecd7d38a6654e26ce94f06e8e38d19d18f0f3646056fe064c9b5e0f679",
    "50ec1de95e3fa8fd906b917d3403c3cce2618fe828c0825eed8adfac91a67d1e",
]


def prepare_categories(ds):
    items, times, tags = array("I"), array("q"), array("Q")
    if ds == "globo":
        with (
            ZipFile(ART / "raw" / SOURCES[ds][0]) as z,
            z.open("articles_metadata.csv") as f,
        ):
            next(f)
            for line in f:
                item, cat, created, *_ = line.split(b",")
                items.append(int(item))
                times.append(int(created))
                tags.append(int(cat))
    elif ds == "retailrocket":
        for index, digest in enumerate(PROPERTY_HASHES, 1):
            path = ART / "raw" / f"retail-properties{index}.zip"
            with path.open("rb") as f:
                assert hashlib.file_digest(f, "sha256").hexdigest() == digest
            with ZipFile(path) as z, z.open(z.namelist()[0]) as f:
                next(f)
                for line in f:
                    if b",categoryid," not in line:
                        continue
                    t, item, _, value = line.split(b",", 3)
                    times.append(int(t))
                    items.append(int(item))
                    tags.append(int(value))
    else:
        with (
            ZipFile(ART / "raw" / SOURCES[ds][0]) as z,
            z.open("yoochoose-clicks.dat") as f,
        ):
            dates = {}
            for line in f:
                _, t, it, tag = line.rstrip().split(b",", 3)
                if t[:10] < b"2014-08-01":
                    continue
                if t[:10] not in dates:
                    dates[t[:10]] = (
                        date.fromisoformat(t[:10].decode()) - EPOCH
                    ).days * DAY
                ms = (
                    (int(t[11:13]) * 60 + int(t[14:16])) * 60 + int(t[17:19])
                ) * 1000 + int(t[20:23])
                items.append(int(it))
                times.append(dates[t[:10]] + ms)
                tags.append(int(tag) if tag.isdigit() and tag != b"0" else 2**63)
    it, tm, tag = map(np.asarray, (items, times, tags))
    # Stable numeric codes. Keep the documented 1–12 product groups and large IDs in
    # separate buckets on YOOCHOOSE, where higher raw values denote brand IDs.
    if ds == "yoochoose":
        tag = np.where(
            tag == 2**63, UNKNOWN, np.where(tag <= 12, tag, 13 + tag % (UNKNOWN - 13))
        )
    elif tag.max() >= UNKNOWN:
        raise ValueError("taxonomy exceeds uint16")
    order = np.lexsort((tag, tm, it))
    it, tm, tag = it[order], tm[order], tag[order].astype(np.uint16)
    new = np.r_[True, (it[1:] != it[:-1]) | (tm[1:] != tm[:-1])]
    starts = np.flatnonzero(new)
    ends = np.r_[starts[1:] - 1, len(it) - 1]
    agg = np.where(tag[starts] == tag[ends], tag[starts], UNKNOWN).astype(np.uint16)
    it, tm = it[starts], tm[starts]
    keep = np.r_[True, (it[1:] != it[:-1]) | (agg[1:] != agg[:-1])]
    keys = np.empty(keep.sum(), dtype=KEY)
    keys["item"] = it[keep]
    keys["time"] = tm[keep]
    np.save(ART / ds / "category_keys.npy", keys)
    np.save(ART / ds / "category_codes.npy", agg[keep])
    print(
        ds,
        "timestamped category changes",
        len(keys),
        "known codes",
        np.unique(agg[agg != UNKNOWN]).size,
        flush=True,
    )


class Taxonomy:
    def __init__(self, ds):
        self.keys = np.load(ART / ds / "category_keys.npy", mmap_mode="r")
        self.values = np.load(ART / ds / "category_codes.npy", mmap_mode="r")

    def at(self, items, time):
        query = np.empty(items.shape, dtype=KEY)
        query["item"] = items
        query["time"] = time
        pos = np.searchsorted(self.keys, query, side="right") - 1
        safe = np.maximum(pos, 0)
        return np.where(
            (pos >= 0) & (self.keys["item"][safe] == items), self.values[safe], UNKNOWN
        ).astype("<u2")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=SOURCES)
    prepare_categories(p.parse_args().dataset)
