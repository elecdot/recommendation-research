"""Freeze one new, verifiably non-overlapping Gowalla cohort after the raw pair audit."""

from pathlib import Path

import numpy as np
from population import RESULT, WORK, original
from scipy import sparse

# isort: split
from common import array_hash, digest, load, new_fold, save_arrays, save_json
from geo_cohorts import grid_cells
from margins import split_profiles


def record(x):
    assert x.has_canonical_format and np.all(x.data == 1)
    return array_hash(x.shape, x.indptr, x.indices, x.data)


def catalogue():
    log = load(RESULT / "origin.json")
    assert log["missing_pairs"] == 0 and digest(WORK / "nonoverlap.npz") == log["matrix"]
    assert digest(WORK / "pairs.npz") == log["locations"]
    x = sparse.load_npz(WORK / "nonoverlap.npz")
    with np.load(WORK / "pairs.npz") as f:
        profiles = dict(f)
    order = np.random.default_rng(258110).permutation(x.shape[0])
    d = order[: len(order) // 4]
    rest = order[len(d) :]
    pop = x[d].getnnz(axis=0)
    top = np.lexsort((np.random.default_rng(258111).permutation(len(pop)), -pop))[:38048]
    assert pop[top].min() >= 2
    items = np.random.default_rng(258112).permutation(top)
    is_dict = np.zeros(x.shape[0], bool)
    is_dict[d] = True
    dict_edges = np.repeat(is_dict, np.diff(x.indptr))
    ptr = np.flatnonzero(dict_edges)
    times = profiles["timestamp"][ptr]
    positions = np.lexsort((ptr, times, x.indices[ptr]))
    sorted_ids = ptr[positions]
    catalog = x.indices[sorted_ids]
    lookup = np.searchsorted(catalog, items)
    assert np.array_equal(catalog[lookup], items)
    coords = profiles["coordinates"][sorted_ids[lookup]]
    assert np.all(np.isfinite(coords)) and np.all(np.abs(coords) <= [90, 180])
    code = np.full(x.shape[1], -1, int)
    code[items] = np.arange(len(items))
    valid = ptr[code[x.indices[ptr]] >= 0]
    mapping = code[x.indices[valid]]
    conflicts = np.unique(
        mapping[np.any(profiles["coordinates"][valid] != coords[mapping], axis=1)]
    )
    market = grid_cells(coords, 0.5)
    xf = x[rest][:, items].tocsr()
    xf.sort_indices()
    size = xf.getnnz(axis=1)
    fit = np.flatnonzero((size >= 2) & (size <= 6))
    labels = np.random.default_rng(258121).permutation(np.flatnonzero(size >= 7))
    assert len(fit) == 21329 and len(labels) == 4766 and xf[fit].nnz == 71323
    groups = {
        "train": fit,
        "screen": labels[:512],
        "validation": labels[512:1024],
        "test": labels[1024:],
    }
    old = original()
    people = profiles["users"]
    union = np.r_[d, *(rest[v] for v in groups.values())]
    assert len(np.unique(union)) == len(union)
    assert not np.intersect1d(old[0], people[union]).size
    assert len(np.intersect1d(old[1], profiles["items"][items])) == 7643
    traits = {
        "groups": {
            k: {"n": len(v), "users": array_hash(people[rest[v]])} for k, v in groups.items()
        },
        "catalog": array_hash(profiles["items"][items]),
        "dict_users": array_hash(people[d]),
        "coordinate_conflicts": len(conflicts),
        "coordinates": array_hash(coords),
        "regions": len(np.unique(market)),
        "market": array_hash(market),
        "checked_users": len(union),
    }
    return xf, groups, coords, market, traits


def create(x, ids, key):
    seed = {"screen": 258131, "validation": 258132, "test": 258133}[key]
    union = x[ids].tocsr()
    n = union.getnnz(axis=1)
    sizes = n - np.rint(0.8 * n).astype(int)
    h, y = split_profiles(union, sizes, seed)
    np.testing.assert_array_equal(h.getnnz(axis=1), sizes)
    assert not h.multiply(y).nnz and (h + y != union).nnz == 0
    sparse.save_npz(WORK / f"{key}-h.npz", h)
    sparse.save_npz(WORK / f"{key}-y.npz", y)
    return {
        "history": record(h),
        "target": record(y),
        "rows": len(n),
        "inputs": h.nnz,
        "targets": y.nnz,
        "seed": seed,
    }


def prepare():
    assert not (WORK / "test-y.npz").exists()
    x, indices, coords, market, stats = catalogue()
    fit = x[indices["train"]].tocsr()
    sparse.save_npz(WORK / "train.npz", fit)
    save_arrays(WORK / "geo.npz", coords=coords, market=market)
    meta = {k: create(x, indices[k], k) for k in ("screen", "validation")}
    info = {
        "split": stats,
        "code": digest(Path(__file__)),
        "source": digest(RESULT / "origin.json"),
        "training": record(fit),
        "warm": int(np.count_nonzero(fit.getnnz(axis=0))),
        "edges": fit.nnz,
        "development": meta,
        "plan": digest(Path(__file__).parent / "design.md"),
    }
    save_json(RESULT / "split.json", info)
    print(
        "eligible",
        stats["groups"]["test"]["n"],
        "warm",
        info["warm"],
        "regions",
        stats["regions"],
        "conflicting IDs",
        stats["coordinate_conflicts"],
    )


def training():
    x = sparse.load_npz(WORK / "train.npz")
    with np.load(WORK / "geo.npz") as f:
        coords, market = f["coords"], f["market"]
    r = load(RESULT / "split.json")
    assert digest(Path(__file__)) == r["code"] and digest(RESULT / "origin.json") == r["source"]
    assert (
        record(x) == r["training"]
        and array_hash(coords) == r["split"]["coordinates"]
        and array_hash(market) == r["split"]["market"]
    )
    return x, coords, market


def profiles(key):
    if key == "test":
        r = load(RESULT / "test-cohort.json")
        assert r["lock"] == digest(RESULT / "lock.json")
    else:
        r = load(RESULT / "split.json")["development"][key]
    h, y = (sparse.load_npz(WORK / f"{key}-{f}.npz") for f in ("h", "y"))
    assert record(h) == r["history"] and record(y) == r["target"]
    return new_fold(h, y)


def final():
    x, groups, _, _, stats = catalogue()
    assert stats == load(RESULT / "split.json")["split"]
    tests = create(x, groups["test"], "test")
    save_json(RESULT / "test-cohort.json", dict(**tests, lock=digest(RESULT / "lock.json")))
    return profiles("test")


if __name__ == "__main__":
    prepare()
