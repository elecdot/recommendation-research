"""Paths, data identities and shared interfaces for the conditional-market study."""

import csv
import json
import os
import sys
from functools import cache
from hashlib import file_digest, sha256
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CACHE = ROOT / "artifacts/ease-market-granularity"
OUT = HERE / "results"
PRIOR = HERE.parent / "ease-activity-null"
sys.path[:0] = [
    str(PRIOR),
    str(HERE.parent / "ease-background-range"),
    str(ROOT / "agents/ease-negative-weight-ranking"),
]
from city import cities
from margins import digest_matrix
from nulls import DATA
from ranking import validation_cohorts
from scoring import Fold

RIDGE = 256
KS = (20, 100, 500)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def array_hash(*arrays):
    h = sha256()
    for a in arrays:
        a = np.asarray(a)
        h.update(str(a.dtype).encode())
        h.update(np.asarray(a.shape, dtype="<i8").tobytes())
        h.update(np.ascontiguousarray(a).view(np.uint8))
    return h.hexdigest()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_text())


def save_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.partial")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False) + "\n")
    tmp.replace(path)


def save_arrays(path, **kwargs):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.partial.npz")
    np.savez_compressed(tmp, **kwargs)
    tmp.replace(path)


@cache
def yelp_train():
    path = DATA / "fit-full.npz"
    assert digest(path) == "e68e651a7a1fca15d9907fc8cd787a4940fb2aac6b27866eba8616b950e205da"
    x = sparse.load_npz(path).tocsr()
    city = cities()
    assert len(city) == x.shape[1] and (city >= 0).sum() == 27311
    np.testing.assert_array_equal(
        np.load(DATA / "item-ids.npy"), np.random.default_rng(130319).permutation(38048)
    )
    assert len(np.unique(city[city >= 0])) == 274 and x[:, city >= 0].nnz == 235112
    return x, city


def yelp_bank():
    path = DATA / "selected-ridge-256-p01.npz"
    assert digest(path) == "39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b"
    return sparse.load_npz(path).tocsr()


def yelp_cohorts():
    assert (
        digest(DATA / "val-history.npz")
        == "42b594a6294769963ada2658f80886e9912a765e1e41942809e97a2d6f44bd03"
    )
    assert (
        digest(DATA / "val-target.npz")
        == "268b79bb5f4575de93496dc2b1f1ca034180e706c2666053e6151c20e2ffb0b2"
    )
    cohorts = validation_cohorts()
    manifest = load(PRIOR / "results/run.json")
    for fold, role in zip(cohorts, ("screen", "assessment")):
        assert (
            sha256(fold.sample.astype("<i8").tobytes()).hexdigest() == manifest[f"{role}_id_sha256"]
        )
        assert not fold.h.multiply(fold.y).nnz
    return cohorts


def new_fold(history, target):
    empty = sparse.csr_matrix(history.shape, dtype=np.float32)
    assert history.shape == target.shape and not history.multiply(target).nnz
    assert np.min(target.getnnz(axis=1)) > 0
    return Fold(history, target, empty, empty, np.arange(history.shape[0]))


def fold_hash(fold):
    return {"inputs": digest_matrix(fold.h), "targets": digest_matrix(fold.y)}


def local_sources(*files):
    return {name: digest(HERE / name) for name in files}
