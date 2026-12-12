"""Construct independent check-in cohorts and materialize only the requested role."""

import argparse
from pathlib import Path

import numpy as np
from common import (
    CACHE,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    new_fold,
    save_arrays,
    save_json,
    yelp_train,
)
from margins import digest_matrix, split_profiles
from scipy import sparse

PLATFORMS = ("fsq", "bright")


def read_first_visits(name):
    base = CACHE / name
    meta = load(OUT / name / "archive.json")
    x = sparse.load_npz(base / "first-visits.npz").tocsr()
    assert meta["csr_sha256"] == array_hash(x.indptr, x.indices, x.data)
    assert digest(base / "location.npz") == meta["locations_sha256"]
    return x


def grid_cells(coords, width):
    grid = np.floor((coords + np.array([90.0, 180.0])) / width).astype(np.int64)
    return np.unique(grid, axis=0, return_inverse=True)[1].astype(np.int32)


def partition(name):
    """Derive positions from frequency/length only. Never materialize held-out outcomes here."""
    x = read_first_visits(name)
    order = np.random.default_rng(874311).permutation(x.shape[0])
    dictionary, rest = np.split(order, [len(order) // 4])
    pop = x[dictionary].getnnz(axis=0)
    n = 38048 if name == "fsq" else 16000
    candidates = np.lexsort((np.random.default_rng(874312).permutation(len(pop)), -pop))[:n]
    assert pop[candidates].min() >= 2
    items = np.random.default_rng(874313).permutation(candidates)
    events = x[rest][:, items].tocsr()
    events.sort_indices()
    lengths = events.getnnz(axis=1)
    if name == "fsq":
        counts = np.bincount(yelp_train()[0].getnnz(axis=1))
        selected = []
        for k in range(18, 30):
            indices = np.random.default_rng(874400 + k).permutation(np.flatnonzero(lengths == k))
            assert len(indices) >= counts[k]
            selected.extend(indices[: counts[k]])
        train = np.array(selected)
        eligible = np.flatnonzero(lengths >= 30)
        splits = [1024, 3072, 15072, 27072]
        keys = ["screen", "validation", "test", "chronology", "unused"]
    else:
        train = np.flatnonzero((lengths >= 2) & (lengths <= 6))
        eligible = np.flatnonzero(lengths >= 7)
        splits = [512, 1024]
        keys = ["screen", "validation", "test"]
    ids = np.random.default_rng(874501).permutation(eligible)
    assert len(ids) > splits[-1]
    groups = {"train": train} | dict(zip(keys, np.split(ids, splits)))
    all_rows = np.concatenate([dictionary, *[rest[v] for v in groups.values()]])
    assert len(np.unique(all_rows)) == len(all_rows)
    return events, items, dictionary, rest, groups


def make_cohort(events, indices, role):
    profiles = events[indices].tocsr()
    lengths = profiles.getnnz(axis=1)
    sizes = lengths - np.rint(0.8 * lengths).astype(int)
    assert min(sizes) > 0
    if role == "chronology":
        history = profiles.copy().astype(np.float32)
        history.data.fill(0)
        for u, (start, end) in enumerate(zip(profiles.indptr[:-1], profiles.indptr[1:])):
            order = np.argsort(profiles.data[start:end], kind="stable")
            history.data[start + order[: sizes[u]]] = 1
        history.eliminate_zeros()
        union = profiles.astype(np.float32)
        union.data.fill(1)
        target = (union - history).tocsr()
    else:
        union = profiles.astype(np.float32)
        union.data.fill(1)
        seed = {"screen": 874511, "validation": 874512, "test": 874513}[role]
        history, target = split_profiles(union, sizes, seed)
    np.testing.assert_array_equal(target.getnnz(axis=1), lengths - sizes)
    return new_fold(history, target)


def training(name):
    base = CACHE / name
    x = sparse.load_npz(base / "train.npz").tocsr()
    with np.load(base / "catalog.npz") as f:
        market = f["market"]
    locked = load(OUT / name / "split.json")
    assert (
        digest_matrix(x) == locked["training_sha256"]
        and array_hash(market) == locked["market_sha256"]
    )
    assert digest(base / "catalog.npz") == locked["catalog_file_sha256"]
    return x, market


def load_cohort(name, role):
    base = CACHE / name
    fold = new_fold(*(sparse.load_npz(base / role / f"{key}.npz") for key in ("history", "target")))
    if role in ("screen", "validation"):
        record = load(OUT / name / "split.json")["groups"][role]
    else:
        record = load(OUT / name / f"{role}-cohort.json")
    assert fold_hash(fold) == record["matrices"]
    return fold


def save_cohort(name, events, indices, role, train):
    fold = make_cohort(events, indices, role)
    folder = CACHE / name / role
    folder.mkdir(parents=True, exist_ok=True)
    sparse.save_npz(folder / "history.npz", fold.h)
    sparse.save_npz(folder / "target.npz", fold.y)
    cold = train.getnnz(axis=0) == 0
    return {
        "matrices": fold_hash(fold),
        "history": int(fold.h.nnz),
        "targets": int(fold.y.nnz),
        "cold_history": int(fold.h[:, cold].nnz),
        "cold_targets": int(fold.y[:, cold].nnz),
    }


def prepare(name):
    events, items, dictionary, rest, groups = partition(name)
    base = CACHE / name
    x = events[groups["train"]].astype(np.float32)
    x.data.fill(1)
    sparse.save_npz(base / "train.npz", x)
    with np.load(base / "location.npz") as meta:
        coords = meta["coords"][items]
        market = meta["market"][items] if name == "fsq" else grid_cells(coords, 0.5)
        categories = meta["category"][items]
    if name == "fsq":
        np.testing.assert_array_equal(
            np.sort(x.getnnz(axis=1)), np.sort(yelp_train()[0].getnnz(axis=1))
        )
    save_arrays(
        base / "catalog.npz", market=market, category=categories, coords=coords, items=items
    )
    records = {}
    for key, ids in groups.items():
        record = {"n": len(ids), "positions_sha256": array_hash(rest[ids].astype("<i8"))}
        if key in ("screen", "validation"):
            record.update(save_cohort(name, events, ids, key, x))
        records[key] = record
    archive = {
        "platform": name,
        "dictionary_users": len(dictionary),
        "dictionary_sha256": array_hash(dictionary),
        "catalog_items": len(items),
        "catalog_sha256": array_hash(items),
        "training_sha256": digest_matrix(x),
        "train_edges": int(x.nnz),
        "groups": records,
        "catalog_file_sha256": digest(base / "catalog.npz"),
        "market_sha256": array_hash(market),
        "markets": len(np.unique(market)),
        "warm_items": int(np.count_nonzero(x.getnnz(axis=0))),
        "preparation_sha256": digest(Path(__file__)),
    }
    save_json(OUT / name / "split.json", archive)
    print(archive)


def open_final(name, role, lock_path):
    """Called by the sealed evaluation runner, after validating the chosen scoring rules."""
    assert role in ("test", "chronology")
    meta = load(OUT / name / "split.json")
    assert load(lock_path)["split_sha256"] == digest(OUT / name / "split.json")
    assert meta["preparation_sha256"] == digest(Path(__file__))
    events, items, dictionary, rest, groups = partition(name)
    assert (
        array_hash(items) == meta["catalog_sha256"]
        and array_hash(dictionary) == meta["dictionary_sha256"]
    )
    for key, v in groups.items():
        assert array_hash(rest[v].astype("<i8")) == meta["groups"][key]["positions_sha256"]
    x, _ = training(name)
    row = save_cohort(name, events, groups[role], role, x)
    save_json(OUT / name / f"{role}-cohort.json", {"screen_lock": digest(lock_path), **row})
    return load_cohort(name, role)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=PLATFORMS)
    prepare(parser.parse_args().platform)
