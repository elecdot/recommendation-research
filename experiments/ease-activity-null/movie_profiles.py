"""Prepare the prospectively specified 32M cohort on the archived 20M item catalog."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from hashlib import file_digest, sha256
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from margins import digest_matrix, split_profiles
from nulls import CACHE, DATA, OUT
from scipy import sparse

MOVIE_DATA = CACHE / "movie-32m"
MOVIE_OUT = OUT / "movie-confirmation"
SINCE = 1577836800  # 2020-01-01T00:00:00Z
OLD = DATA.parent / "ml-20m"
SOURCE_MD5 = "d472be332d4daa821edc399621853b57"


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return file_digest(stream, algorithm).hexdigest()


def unique_links(archive, dataset):
    links = defaultdict(list)
    occurrences = Counter()
    with archive.open(f"{dataset}/links.csv") as source:
        for r in csv.DictReader(TextIOWrapper(source, encoding="utf-8-sig")):
            code = r["imdbId"].strip()
            if code.isdigit() and int(code) > 0:
                movie = int(r["movieId"])
                links[int(code)].append(movie)
                occurrences[movie] += 1
    return {
        code: ids[0]
        for code, ids in links.items()
        if len(ids) == 1 and occurrences[ids[0]] == 1
    }


def profiles(stream, lookup):
    """Yield date-eligible users, total positive ratings and their distinct mapped positives."""
    assert next(stream).decode("utf-8-sig").strip() == "userId,movieId,rating,timestamp"
    previous = 0
    eligible = True
    likes = mapped_count = 0
    mapped = set()
    for line in stream:
        user, movie, rating, stamp = line.split(b",")
        user = int(user)
        if user != previous:
            assert user > previous
            if eligible and previous:
                yield previous, likes, mapped_count, sorted(mapped)
            previous, eligible, likes, mapped_count, mapped = user, True, 0, 0, set()
        if int(stamp) < SINCE:
            eligible = False
        if eligible and float(rating) >= 4:
            likes += 1
            column = lookup.get(int(movie))
            if column is not None:
                mapped_count += 1
                mapped.add(column)
    if eligible and previous:
        yield previous, likes, mapped_count, sorted(mapped)


def user_matrix(records, catalog):
    sizes = np.array([len(items) for _, items in records])
    indices = np.concatenate([items for _, items in records]).astype(np.int32)
    return sparse.csr_matrix(
        (np.ones(len(indices), np.float32), indices, np.r_[0, np.cumsum(sizes)]),
        shape=(len(records), catalog),
    )


def digest_ids(ids):
    return sha256(np.asarray(ids, dtype="<i8").tobytes()).hexdigest()


def prepare(archive_path, checksum_path):
    (published,) = re.findall(r"\b[0-9a-fA-F]{32}\b", checksum_path.read_text())
    published = published.lower()
    assert published == SOURCE_MD5 and digest(archive_path, "md5") == published
    old_archive = OLD.parent / "ml-20m.zip"
    assert (
        digest(old_archive)
        == "96f243c338a8665f6bcc89c53edf6ee39162a846940de6b7c8c48aeada765ff3"
    )
    catalog = np.load(OLD / "item-ids.npy")
    old_column = {int(movie): i for i, movie in enumerate(catalog)}
    with ZipFile(old_archive) as old, ZipFile(archive_path) as new:
        old_links = unique_links(old, "ml-20m")
        new_links = unique_links(new, "ml-32m")
        lookup = {
            new_links[code]: old_column[movie]
            for code, movie in old_links.items()
            if movie in old_column and code in new_links
        }
        low, high = [], []
        date_users = total_likes = mapped_likes = distinct_likes = 0
        with new.open("ml-32m/ratings.csv") as stream:
            for uid, likes, linked, items in profiles(stream, lookup):
                date_users += 1
                total_likes += likes
                mapped_likes += linked
                distinct_likes += len(items)
                if 18 <= len(items) <= 29:
                    low.append((uid, np.asarray(items, np.int32)))
                elif len(items) >= 30:
                    high.append((uid, np.asarray(items, np.int32)))
    train_order = np.random.default_rng(3212101).permutation(len(low))[:13710]
    eval_order = np.random.default_rng(3212102).permutation(len(high))
    n_screen = min(1024, len(high) // 3)
    groups = {
        "train": [low[i] for i in train_order],
        "screen": [high[i] for i in eval_order[:n_screen]],
        "final": [high[i] for i in eval_order[n_screen : n_screen + 5000]],
    }
    assert all(groups.values())
    ids = {name: [u for u, _ in records] for name, records in groups.items()}
    assert sum(map(len, ids.values())) == len(set().union(*ids.values()))
    MOVIE_DATA.mkdir(parents=True, exist_ok=True)
    MOVIE_OUT.mkdir(parents=True, exist_ok=True)
    train = user_matrix(groups["train"], len(catalog))
    sparse.save_npz(MOVIE_DATA / "train.npz", train)
    warm = train.getnnz(axis=0) > 0
    meta = {
        "source_32m_md5": published,
        "source_32m_sha256": digest(archive_path),
        "catalog_sha256": digest(OLD / "item-ids.npy"),
        "catalog_items": len(catalog),
        "uniquely_mapped_catalog_items": len(lookup),
        "users_after_date": date_users,
        "positive_ratings_after_date": total_likes,
        "mapped_positive_ratings": mapped_likes,
        "distinct_mapped_positives": distinct_likes,
        "eligible_train_users": len(low),
        "eligible_evaluation_users": len(high),
        "train_users": len(train_order),
        "train_edges": int(train.nnz),
        "warm_items": int(warm.sum()),
        "train_sha256": digest_matrix(train),
        "user_id_hashes": {name: digest_ids(v) for name, v in ids.items()},
    }
    for name, seed in (("screen", 3212103), ("final", 3212104)):
        union = user_matrix(groups[name], len(catalog))
        lengths = union.getnnz(axis=1)
        h, y = split_profiles(union, lengths - np.rint(0.8 * lengths).astype(int), seed)
        folder = MOVIE_DATA / name
        folder.mkdir(exist_ok=True)
        sparse.save_npz(folder / "history.npz", h)
        sparse.save_npz(folder / "targets.npz", y)
        meta[name] = {
            "users": len(groups[name]),
            "history_edges": int(h.nnz),
            "target_edges": int(y.nnz),
            "history_sha256": digest_matrix(h),
            "target_sha256": digest_matrix(y),
        }
        if name == "screen":
            meta[name]["cold_targets"] = int(y[:, ~warm].nnz)
    (MOVIE_OUT / "split.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("published_md5", type=Path)
    args = parser.parse_args()
    prepare(args.archive, args.published_md5)
