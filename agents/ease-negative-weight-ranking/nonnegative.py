"""Refit positive-only links under the same penalized reconstruction objective."""

import argparse
import ctypes
import subprocess
from hashlib import sha256

import numpy as np
from data import ART, HERE
from graph import metrics
from scipy import optimize, sparse
from scoring import load_fold
from study import KS, METRICS, RESULTS, read_rows, write_rows


def objective(w, design, cross, ridge):
    pred = design @ w
    value = 0.5 * (pred @ pred + ridge * (w @ w)) - cross @ w
    gradient = design.T @ pred + ridge * w - cross
    return value, gradient


def solve(x, gram, ridge, tolerance=1e-5):
    source = HERE / "nonnegative.cpp"
    path = ART / f"nonnegative-{sha256(source.read_bytes()).hexdigest()[:12]}.so"
    if not path.exists():
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-fopenmp", "-shared", "-fPIC", str(source), "-o", str(path)],
            check=True,
        )
    fn = ctypes.CDLL(str(path)).nonnegative_ridge
    fn.argtypes = (
        [ctypes.c_int] * 2
        + [ctypes.c_void_p] * 5
        + [ctypes.c_double] * 2
        + [ctypes.c_int]
        + [ctypes.c_void_p] * 3
    )
    fn.restype = None
    xt = x.T.tocsr()
    result = np.zeros_like(gram.data, dtype=np.float32)
    error = np.empty(x.shape[1], dtype=np.float64)
    sweeps = np.empty(x.shape[1], dtype=np.int32)
    arrays = [xt.indptr, xt.indices, gram.indptr, gram.indices]
    assert all(a.dtype == np.int32 for a in arrays) and gram.dtype == np.float32
    fn(
        *x.shape,
        *(z.ctypes.data for z in [*arrays, gram.data]),
        ridge,
        tolerance,
        200,
        *(z.ctypes.data for z in [result, error, sweeps]),
    )
    # Highly collinear profiles can converge slowly under cyclic updates.
    # Polish those columns on their feasible support using a second optimizer.
    failed = np.flatnonzero(error > tolerance)
    if len(failed):
        print(f"polishing {len(failed)} columns at ridge {ridge}", flush=True)
        source_columns = x.tocsc()
        for target in failed:
            lo, hi = gram.indptr[target : target + 2]
            entries = np.arange(lo, hi)[gram.indices[lo:hi] != target]
            columns = gram.indices[entries]
            design = source_columns[:, columns].astype(np.float64)
            design = design[design.getnnz(axis=1) > 0].tocsr()
            cross = gram.data[entries].astype(np.float64)
            scale = max(1.0, cross.max())
            opt = optimize.minimize(
                objective,
                result[entries].astype(float),
                method="L-BFGS-B",
                jac=True,
                args=(design, cross, ridge),
                bounds=optimize.Bounds(0, np.inf),
                options={"gtol": tolerance * scale * 0.15, "ftol": 1e-15, "maxiter": 2500, "maxls": 50},
            )
            w = opt.x
            result[entries] = w
            grad = objective(w, design, cross, ridge)[1]
            error[target] = np.max(np.where(w > 0, abs(grad), np.maximum(-grad, 0))) / scale
    assert error.max() <= tolerance, (error.max(), sweeps.max())
    graph = sparse.csr_matrix((result, gram.indices.copy(), gram.indptr.copy()), shape=gram.shape)
    graph.eliminate_zeros()
    return graph.T.tocsr(), float(error.max()), int(sweeps.max())


def run(name, stage):
    folder = ART / name
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    gram = (x.T @ x).tocsr()
    path = RESULTS / "nonnegative-validation" / f"{name}.csv"
    if stage == "val":
        if path.exists():
            return
        fold = load_fold(folder, "val", 1024)
        rows = []
        for ridge in (1, 8, 32, 128, 512, 2048):
            g, err, sweeps = solve(x, gram, ridge)
            value = metrics(fold, g, None, [100])[:, 0, 0].mean()
            rows.append(
                {
                    "ridge": ridge,
                    "ndcg100": f"{value:.9f}",
                    "nonzeros": g.nnz,
                    "max_kkt": err,
                    "max_sweeps": sweeps,
                }
            )
            print(name, "nonnegative", ridge, rows[-1]["ndcg100"], flush=True)
        write_rows(path, rows)
    else:
        best = max(read_rows(path), key=lambda r: float(r["ndcg100"]))
        g, _, _ = solve(x, gram, float(best["ridge"]))
        fold = load_fold(folder, "test")
        event = metrics(fold, g, None, KS)
        write_rows(
            RESULTS / "nonnegative-test" / f"{name}.csv",
            [
                dict(k=k, **{m: f"{v:.9f}" for m, v in zip(METRICS, avg)})
                for k, avg in zip(KS, event.mean(axis=0))
            ],
        )
        np.save(folder / "events-nonnegative.npy", event.astype(np.float32))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    a = p.parse_args()
    run(a.dataset, a.stage)
