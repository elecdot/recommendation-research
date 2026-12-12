"""Read the two public check-in releases into anonymous first-visit matrices.

Only the local ignored cache contains records. No model fitting or ranking here.
"""

import argparse
import gzip
from datetime import date, timedelta
from zipfile import ZipFile

import numpy as np
from common import CACHE, OUT, array_hash, digest, save_arrays, save_json
from scipy import sparse
from scipy.spatial import cKDTree

SOURCES = {
    "fsq": (
        "dataset_TIST2015.zip",
        "a2b2a0495aa9db369bc0cd596dddd412f36640b08bae5b3166402133cab4767b",
    ),
    "bright": (
        "loc-brightkite_totalCheckins.txt.gz",
        "7e35e86b74b5bc80043b7506984b054f16d2553a18e10a5f3ae121cdb0bd8361",
    ),
}


def source(name):
    archive, expected = SOURCES[name]
    path = CACHE / "sources" / archive
    if digest(path) != expected:
        raise ValueError(f"Unexpected {archive} source bytes")
    return path


def datedict():
    days = {}
    current = date(2012, 4, 1)
    while current < date(2013, 10, 1):
        key = current.strftime("%a %b %d %Y").encode()
        days[key] = (current - date(1970, 1, 1)).days * 86400
        current += timedelta(days=1)
    return days


def fsq():
    with ZipFile(source("fsq")) as z:
        venues, categories, regions = {}, {}, {}
        n = 3680126
        coords = np.empty((n, 2), np.float64)
        category = np.empty(n, np.int16)
        country = np.empty(n, np.int16)
        centers = []
        with z.open("dataset_TIST2015_Cities.txt") as file:
            for line in file:
                _, lat, lon, region, *_rest = line.rstrip(b"\r\n").split(b"\t")
                centers.append((float(lat), float(lon), regions.setdefault(region, len(regions))))
        with z.open("dataset_TIST2015_POIs.txt") as file:
            for i, line in enumerate(file):
                key, lat, lon, kind, region = line.rstrip(b"\r\n").split(b"\t")
                venues[key] = i
                coords[i] = (float(lat), float(lon))
                country[i] = regions[region]
                category[i] = categories.setdefault(kind, len(categories))
        assert len(venues) == n and len(centers) == 415
        days = datedict()
        records = np.empty((33263633, 3), np.int32)
        k = 0
        with z.open("dataset_TIST2015_Checkins.txt") as file:
            for line in file:
                user, item, stamp, _ = line.split(b"\t")
                if len(stamp) != 30:
                    continue
                base = days[stamp[:11] + stamp[-4:]]
                hour, minute, second = map(int, stamp[11:19].split(b":"))
                assert stamp[19:26] == b" +0000 " and hour < 24 and minute < 60 and second < 60
                records[k] = (int(user), venues[item], base + hour * 3600 + minute * 60 + second)
                k += 1
        assert k == 33263631
    return records[:k], coords, category, country, np.asarray(centers)


def brightkite():
    records = np.empty((4747287, 3), np.int32)
    venues = {}
    coords = []
    k = 0
    with gzip.open(source("bright")) as file:
        for line in file:
            parts = line.rstrip(b"\r\n").split(b"\t")
            if len(parts) != 5 or not all(parts):
                continue
            user, stamp, lat, lon, item = parts
            lat, lon = float(lat), float(lon)
            if not (-90 <= lat <= 90 and -180 <= lon <= 180) or (lat, lon) == (0.0, 0.0):
                continue
            if item not in venues:
                venues[item] = len(venues)
                coords.append((lat, lon))
            timestamp = int(np.datetime64(stamp.rstrip(b"Z").decode("ascii"), "s").astype(np.int64))
            records[k] = (int(user), venues[item], timestamp)
            k += 1
    assert k == 4491035
    # One venue with inconsistent coordinates has only three users. It cannot enter
    # the training-degree-restricted dictionary. Keep the first coordinates for indexing.
    dummy = np.full(len(coords), -1, np.int16)
    return records[:k], np.asarray(coords), dummy, dummy, np.empty((0, 3))


def unit_vectors(points):
    lat, lon = np.radians(points[:, :2]).T
    return np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def nearest_city(coords, country, centers):
    labels = np.full(len(coords), -1, np.int32)
    distance = np.full(len(coords), np.inf)
    for region in np.unique(country):
        catalog = np.flatnonzero(country == region)
        valid = np.flatnonzero(centers[:, 2] == region)
        tree = cKDTree(unit_vectors(centers[valid]))
        d, idx = tree.query(unit_vectors(coords[catalog]))
        distance[catalog] = 2 * 6371.0088 * np.arcsin(np.clip(d / 2, 0, 1))
        labels[catalog] = valid[idx]
    return labels, distance


def main(name):
    folder = CACHE / name
    folder.mkdir(exist_ok=True, parents=True)
    raw, coords, cat, country, centers = fsq() if name == "fsq" else brightkite()
    print(name, "valid records", len(raw), flush=True)
    # UTC time is the last tie-breaker, since both releases can have out-of-order repeats.
    sorted_ids = np.lexsort((raw[:, 2], raw[:, 1], raw[:, 0]))
    sorted_events = raw[sorted_ids]
    del sorted_ids
    keep = np.r_[True, np.any(sorted_events[1:, :2] != sorted_events[:-1, :2], axis=1)]
    first = sorted_events[keep]
    del sorted_events, keep
    users, rows = np.unique(first[:, 0], return_inverse=True)
    x = sparse.csr_matrix((first[:, 2], (rows, first[:, 1])), shape=(len(users), len(coords)))
    assert x.nnz == len(first) and x.has_canonical_format
    assert x.data.min() > 0
    path = folder / "first-visits.npz"
    sparse.save_npz(path, x)
    meta = {
        "source_sha256": SOURCES[name][1],
        "raw_valid": len(raw),
        "users": len(users),
        "venues": len(coords),
        "edges": int(x.nnz),
        "earliest": str(np.datetime64(int(x.data.min()), "s")),
        "latest": str(np.datetime64(int(x.data.max()), "s")),
        "csr_sha256": array_hash(x.indptr, x.indices, x.data),
        "ids_sha256": array_hash(users),
    }
    if name == "fsq":
        labels, distance = nearest_city(coords, country, centers)
        meta["km_quantiles_50_90_99_max"] = np.percentile(distance, [50, 90, 99, 100]).tolist()
        meta["outside_50km"] = int((distance > 50).sum())
    else:
        labels = cat.copy()
        distance = np.full(len(cat), np.inf)
    save_arrays(
        folder / "location.npz",
        coords=coords,
        category=cat,
        country=country,
        centers=centers,
        market=labels,
        distance=distance,
    )
    meta["locations_sha256"] = digest(folder / "location.npz")
    save_json(OUT / name / "archive.json", meta)
    print(meta, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=tuple(SOURCES))
    main(parser.parse_args().name)
