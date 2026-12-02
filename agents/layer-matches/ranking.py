"""Candidate-level metrics and training-only depth features."""

import ctypes
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import sparse
from scipy.linalg import hadamard

from data import ART, HERE, labels_at
from train import model_dir, numpy_layers


DISCOUNTS = 1 / np.log2(np.arange(2, 12))
ROT = (hadamard(64) * np.random.default_rng(1907).choice([-1, 1], 64)[:, None] / 8).astype(np.float32)


def parity(states):
    even = np.mean(states[::2], axis=0)
    odd = np.mean(states[1::2], axis=0)
    return (even + odd) / 2, (even - odd) / 2


class Backbone:
    def __init__(self, name, depth, seed):
        self.name, self.depth, self.seed = name, depth, seed
        self.fit = sparse.load_npz(ART / name / "fit.npz")
        directory = model_dir(name, depth, seed)
        record = json.loads((directory / "train.json").read_text())
        if record["config"]["maximum"] != 7000:
            raise ValueError(f"Calibration requires the extended backbone in {directory}")
        base = np.load(directory / "base.npy")
        self.fingerprint = sha256(base.tobytes()).hexdigest()
        assert record["base_hash"] == self.fingerprint
        us, it = numpy_layers(self.fit, base, depth)
        self.up, self.ud = parity(us)
        self.ip, self.idiff = parity(it)
        degree = np.diff(self.fit.indptr)
        cuts = np.quantile(degree[degree > 0], [1/3, 2/3])
        self.groups = np.searchsorted(cuts, degree, side="left").astype(np.int32)


class View:
    def __init__(self, name, part, size, groups):
        folder = ART / name
        with np.load(folder / f"candidates-{part}.npz") as data:
            self.users = data["users"]
            self.cloud = data["rank"][:, :size].copy()
        self.ids = np.sort(self.cloud, axis=1)
        labels = sparse.load_npz(folder / ("test.npz" if part == "test" else "val.npz"))
        self.truth = labels_at(labels, self.users, self.ids)
        self.counts = labels[self.users].getnnz(axis=1)
        totals=folder/("test-counts.npy" if part=="test" else "val-counts.npy")
        if totals.exists():self.counts=np.load(totals)[self.users]
        self.inv_ideal = 1 / np.cumsum(DISCOUNTS)[np.minimum(self.counts, 10)-1]
        self.groups = np.ascontiguousarray(groups[self.users], dtype=np.int32)

    def metrics(self, score):
        top = np.argsort(-score, axis=1, kind="stable")[:, :10]
        hit = np.take_along_axis(self.truth, top, axis=1)
        return dict(ndcg=(hit @ DISCOUNTS) * self.inv_ideal, recall=hit.sum(axis=1)/self.counts,
                    hits=hit.sum(axis=1), top=np.take_along_axis(self.ids, top, axis=1))


def dot_at(query, table, ids):
    output = np.empty(ids.shape, dtype=np.float32)
    for start in range(0, len(ids), 48):
        stop = start + 48
        output[start:stop] = np.einsum("ud,uid->ui", query[start:stop], table[ids[start:stop]], optimize=False)
    return output


def load_kernel():
    source = HERE / "calibration.cpp"
    libdir = ART / "bin"
    libdir.mkdir(parents=True, exist_ok=True)
    target = libdir / f"cal-{sha256(source.read_bytes()).hexdigest()[:16]}.so"
    if not target.exists():
        with tempfile.TemporaryDirectory(dir=libdir) as directory:
            built = Path(directory) / "cal.so"
            subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fPIC", "-shared",
                            str(source), "-o", str(built)], check=True)
            os.replace(built, target)
    fn = ctypes.CDLL(str(target)).assess
    fn.argtypes = [ctypes.c_int] * 3 + [ctypes.c_void_p] * 6
    fn.restype = None
    return fn


def calibration_scores(view, features, weights):
    if not hasattr(calibration_scores, "kernel"):
        calibration_scores.kernel = load_kernel()
    feats = np.ascontiguousarray(features, dtype=np.float32)
    grid = np.ascontiguousarray(weights, dtype=np.float32)
    out = np.zeros((len(grid), 4), dtype=np.float64)
    n, m = view.ids.shape
    arrays = (feats, grid, view.truth, view.groups, view.inv_ideal, out)
    calibration_scores.kernel(n, m, len(grid), *(a.ctypes.data for a in arrays))
    return out / np.maximum([n, *np.bincount(view.groups, minlength=3)], 1)
