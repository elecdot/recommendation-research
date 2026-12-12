"""Complete fits, random fragmentation and the exact Gram averaged over all fragmentations."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from cohorts import ARMS, BLOCKS, RESULT, WORK, survival, training

# isort: split
# Loading cohorts first also locates the shared study modules.
from arms import groups_for, pool_small
from common import RIDGE, array_hash, digest, load, save_arrays, save_json
from compact import learned_groups
from context import context
from fit import inverse
from markets import kernel
from nulls import fit_bank, retained_weights
from ranking import Scorer
from references import classes, draw_fit, pool
from scipy import sparse
from study import write_rows

BASE = WORK / "models"
RESULTS = RESULT / "fits"


def expected_blocks(x, ridge=RIDGE, step=192):
    """Woodbury identity for a positive diagonal plus a row-weighted sparse Gram."""
    prob = survival(x.getnnz(axis=1))
    scale = ridge + x.T @ (1 - prob)
    u = (
        x.astype(float)
        .multiply(np.sqrt(prob)[:, None])
        .multiply((1 / np.sqrt(scale))[None, :])
        .tocsr()
    )
    small_inv = inverse((u @ u.T).toarray(order="F"), 1.0)
    z = u.T.tocsr()
    for start in range(0, len(scale), step):
        end = min(start + step, len(scale))
        rows = (z @ np.ascontiguousarray((z[start:end] @ small_inv).T)).T
        diagonal = np.arange(end - start), np.arange(start, end)
        rows /= 1.0 - rows[diagonal][:, None]
        rows *= np.sqrt(scale[start:end, None] / scale)
        rows[diagonal] = 0.0
        yield start, np.ascontiguousarray(rows, np.float32)


def attenuated(x):
    warm = np.flatnonzero(x.getnnz(axis=0))
    n = len(warm)
    values, loc, tau = retained_weights(
        expected_blocks(x[:, warm].tocsr()),
        x.shape[1],
        lambda start, idx: (start * n + idx).astype(np.int32),
    )
    matrix = sparse.csr_matrix(
        (values, (warm[loc % n], warm[loc // n])), shape=(x.shape[1], x.shape[1])
    )
    return matrix, {
        "cutoff": tau,
        "retained": matrix.nnz,
        "negative": int((values < 0).sum()),
        "negative_mass": -values[values < 0].sum(dtype=float),
    }


def name(block, arm):
    return f"{block}-{arm}"


def fixed_market():
    ctx = context("fsq")
    labels = ctx.encoder.labels("visits-64").copy()
    return labels


def merge(freq, labels):
    return pool_small(groups_for("both", freq, labels), freq)


def fit_one(block, arm):
    tag = name(block, arm)
    binary = BASE / (tag + ".npz")
    groups = BASE / (tag + "-groups.npz")
    manifest = RESULTS / (tag + ".json")
    if manifest.exists():
        r = load(manifest)
        assert r["bytes"] == digest(binary) and r["codes_file"] == digest(groups)
        return r
    x = training(block, arm)
    model, meta = attenuated(x) if arm == "expected" else fit_bank(x)
    model.sort_indices()
    assert not model.diagonal().any() and np.all(model.data != 0.0)
    sparse.save_npz(binary, model)
    sc = Scorer(x, model)
    with np.load(BASE / "original-labels.npz") as data:
        labels = data["fixed"]
    fixed = merge(sc.freq, labels)
    fresh = merge(sc.freq, learned_groups(x, sc, "visits", 64)) if arm != "expected" else fixed
    save_arrays(groups, fixed=fixed, fresh=fresh)
    record = {
        "block": block,
        "arm": arm,
        "users": x.shape[0],
        "edges": x.nnz,
        "warm": len(sc.warm),
        "cutoff": float(meta["cutoff"]),
        "positive": sc.positive.nnz,
        "negative": sc.negative.nnz,
        "ties": int((abs(model.data) == meta["cutoff"]).sum()),
        "p_weight": float(sc.positive.data.sum(dtype=float)),
        "m_weight": float(sc.negative.data.sum(dtype=float)),
        "fixed_classes": int(fixed.max() + 1),
        "classes": int(fresh.max() + 1),
        "fixed_identity": array_hash(fixed),
        "codes_file": digest(groups),
        "bytes": digest(binary),
    }
    save_json(manifest, record)
    return record


def reference(i):
    x = training(0, "intact")
    p = np.zeros(x.shape[1], np.int32)
    return draw_fit(x, p, WORK / "degree", 302, i, 128, "margins")


def prepare(workers):
    kernel()
    BASE.mkdir(exist_ok=True, parents=True)
    RESULTS.mkdir(exist_ok=True, parents=True)
    assert not (WORK / "test.npz").exists()
    save_arrays(BASE / "original-labels.npz", fixed=fixed_market())
    todo = [(0, "intact")] + [(b, k) for b in BLOCKS for k in ARMS]
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as jobs:
        handles = [jobs.submit(fit_one, *params) for params in todo]
        refs = [jobs.submit(reference, i) for i in range(4)]
        for job in as_completed(handles + refs):
            r = job.result()
            print(r.get("block", "degree"), r.get("arm", r.get("chain")), r["negative"], flush=True)
    summary = [job.result() for job in handles]
    assert all(len({r["fixed_identity"] for r in summary if r["block"] == b}) == 1 for b in BLOCKS)
    assert all(r["cutoff"] > 0 for r in summary)
    write_rows(RESULT / "fits.csv", summary)
    write_rows(RESULT / "degree.csv", [job.result() for job in refs])
    x = training(0, "intact")
    classes0 = classes(x.getnnz(axis=0), np.zeros(x.shape[1], np.int32))[1]
    d = pool(WORK / "degree", tuple(range(4)), 128, classes0)
    save_arrays(BASE / "degree.npz", d=d)
    save_json(
        RESULT / "fit-lock.json",
        {
            "split": digest(RESULT / "split.json"),
            "design": digest(Path(__file__).parent / "design.md"),
            "code": digest(Path(__file__)),
            "rows": digest(RESULT / "fits.csv"),
            "degree": digest(BASE / "degree.npz"),
            "labels": digest(BASE / "original-labels.npz"),
        },
    )


def load_model(block, arm):
    tag = name(block, arm)
    file = BASE / (tag + ".npz")
    groups = BASE / (tag + "-groups.npz")
    info = load(RESULTS / (tag + ".json"))
    assert digest(file) == info["bytes"] and digest(groups) == info["codes_file"]
    with np.load(groups) as f:
        codes = dict(f)
    return Scorer(training(block, arm), sparse.load_npz(file)), codes


def check():
    rng = np.random.default_rng(66203)
    x = np.zeros((128, 98))
    for u, row in enumerate(x):
        row[rng.choice(len(row), rng.integers(18, 30), False)] = 1
    p = survival(x.sum(1))
    gram = (x.T * p) @ x
    np.fill_diagonal(gram, x.sum(0))
    for ridge in (1.0, 256.0):
        ref = np.linalg.inv(gram + ridge * np.eye(len(gram)))
        val = -ref / np.diag(ref)
        np.fill_diagonal(val, 0)
        rows = np.vstack([v for _, v in expected_blocks(sparse.csr_matrix(x), ridge, 23)])
        np.testing.assert_allclose(val, rows.T, rtol=2e-6, atol=1e-10)
    # Enumerate all pair counts within balanced pieces for every eligible length.
    for n in range(18, 30):
        pairs = sum(len(v) * (len(v) - 1) for v in np.array_split(np.arange(n), 6))
        assert abs(survival(n) - pairs / (n * (n - 1))) < 1.0e-14
    print(
        "Weighted Woodbury agrees with explicit inversion. All pair survival probabilities verified."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", choices=("check", "prepare"))
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    check()
    if args.job == "prepare":
        prepare(args.workers)
