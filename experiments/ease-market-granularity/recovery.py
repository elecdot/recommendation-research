"""Test the conditional nonnegative regression and the effect of missing small coefficients."""

import argparse
import ctypes
import os
import subprocess
import time
from functools import cache

import numpy as np
from common import CACHE, HERE, OUT, RIDGE, array_hash, digest, save_json
from context import TASKS, base_data, training_model
from scipy import sparse
from scipy.linalg.lapack import dpotrf, dpotrs
from study import write_rows


@cache
def kernel():
    src = HERE / "nonnegative.cpp"
    path = CACHE / f"recovery-{digest(src)[:16]}.so"
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fopenmp",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(path)
    fn = ctypes.CDLL(str(path)).recover
    fn.argtypes = (
        [ctypes.c_int] * 3
        + [ctypes.c_void_p] * 6
        + [ctypes.c_double, ctypes.c_double, ctypes.c_int]
        + [ctypes.c_void_p] * 3
    )
    fn.restype = None
    return fn


def recover(xt, columns, q, ridge=RIDGE, tol=1e-12):
    """Solve each target using item-to-user incidence lists and positive columns as rows."""
    q = q.tocsr().astype(np.float64, copy=False)
    columns = np.ascontiguousarray(columns, np.int32)
    shape = len(columns), xt.shape[0]
    assert q.shape == shape and q.has_canonical_format and xt.has_canonical_format
    assert (q.data > 0).all() and (xt.data == 1).all()
    assert not np.any(np.asarray(q[np.arange(len(columns)), columns]))
    assert np.all((columns >= 0) & (columns < xt.shape[0]))
    first = np.empty(shape, np.float64)
    solution = np.empty_like(first)
    stats = np.empty((len(columns), 4), np.float64)
    inputs = (columns, xt.indptr, xt.indices, q.indptr, q.indices, q.data)
    assert (
        all(a.dtype == np.int32 and a.flags.c_contiguous for a in inputs[:-1])
        and q.data.flags.c_contiguous
    )
    kernel()(
        xt.shape[1],
        xt.shape[0],
        len(columns),
        *(a.ctypes.data for a in inputs),
        float(ridge),
        tol,
        1000,
        first.ctypes.data,
        solution.ctypes.data,
        stats.ctypes.data,
    )
    assert np.max(stats[:, 2]) <= tol and np.max(stats[:, 3]) < 2e-8
    assert np.min(solution) >= 0 and np.all(solution <= first + 2e-13)
    return first, solution, stats


def exact(x, columns, ridge=RIDGE):
    """Independent double-precision linear solve. Return columns represented by rows."""
    dual = x.shape[0] < x.shape[1]
    n = x.shape[1]
    gram = (x @ x.T if dual else x.T @ x).toarray(order="F")
    np.fill_diagonal(gram, gram.diagonal() + ridge)
    L, info = dpotrf(gram, lower=1, overwrite_a=1, clean=0)
    assert info == 0
    if dual:
        target = x[:, columns].toarray(order="F")
    else:
        target = np.zeros((n, len(columns)), dtype=float, order="F")
        target[columns, np.arange(len(columns))] = 1.0
    sol, info = dpotrs(L, target, lower=1, overwrite_b=1)
    assert info == 0
    del L, gram
    pos = (np.arange(len(columns)), columns)
    if dual:
        B = np.ascontiguousarray((x.T @ sol).T)
        B /= 1.0 - B[pos][:, None]
    else:
        B = np.ascontiguousarray(sol.T)
        B /= -B[pos][:, None]
    B[pos] = 0.0
    return B


def sum2(a):
    return np.einsum("ij,ij->i", a, a)


def sample(name):
    x, _ = base_data(name)
    freq = x.getnnz(axis=0)
    warm = np.flatnonzero(freq)
    x = x[:, warm].astype(np.float64)
    xt = x.T.tocsr()
    bank = training_model(name)[warm][:, warm]
    cutoff = float(abs(bank.data).min())
    rng = np.random.default_rng(186413)
    random = rng.choice(len(warm), 256, replace=False)
    top = np.argsort(-freq[warm], kind="stable")[:64]
    ids, inv = np.unique(np.r_[random, top], return_inverse=True)
    signed = exact(x, ids)
    positive = np.maximum(signed, 0.0)
    negative = np.maximum(-signed, 0.0)
    q_bank = bank[:, ids].T.toarray().astype(float)
    q = np.maximum(q_bank, 0.0)
    m = np.maximum(-q_bank, 0.0)
    # Use the same quantization before thresholding as in the reference fit.
    actual = signed.astype(np.float32)
    changed = np.where(abs(actual) >= cutoff, actual, 0.0) != q_bank
    max_gap = float(np.max(np.abs(actual[changed] - q_bank[changed]), initial=0))
    assert max_gap < 1e-8
    init, fitted, stats = recover(xt, ids, sparse.csr_matrix(q))
    reference, check, precision = recover(xt, ids, sparse.csr_matrix(positive))
    np.testing.assert_allclose(negative, check, atol=1e-10, rtol=2e-6)
    # Test each side of the finite-penalty identity and the strong-convexity displacement bound.
    y = x @ ((positive - q).T)
    err = fitted - negative
    lhs = sum2((x @ err.T + 0.5 * y).T) + RIDGE * sum2(err)
    rhs = 0.25 * sum2(y.T)
    assert np.all(lhs <= rhs + 1e-10)
    d = freq[warm].astype(float)
    rowbasis = np.asarray(x.T @ np.ones((x.shape[0], 1))).ravel()
    np.testing.assert_array_equal(rowbasis, d)

    def u(v):
        return ((x.T @ (x @ v.T)).T - v * d) / (RIDGE + d)

    direct = (x[:, ids].T @ x).toarray()
    direct[np.arange(len(ids)), ids] = 0.0
    direct /= RIDGE + d
    up = u(q)
    um = u(m)
    native = q - direct + up - um
    lost = signed - (q - m)
    remainder = lost + u(lost)
    gaps = native + remainder - m
    gaps[np.arange(len(ids)), ids] = 0.0
    assert abs(gaps).max() < 1e-10
    assert np.all(negative <= reference + 1e-10)
    np.testing.assert_allclose(
        init * (q == 0),
        np.where(
            (q == 0) & (np.arange(len(warm))[None, :] != ids[:, None]),
            np.maximum(up - direct, 0),
            0,
        ),
        atol=1e-12,
    )
    rows = []
    for group, idx in (("random", inv[:256]), ("popular", inv[256:])):
        for arm, v in (
            ("upper_full_P", reference),
            ("first", init),
            ("fit", fitted),
            ("actual", negative),
        ):
            for pruned in (False, True):
                estimate = (
                    np.where(v[idx].astype(np.float32) >= cutoff, v[idx], 0.0) if pruned else v[idx]
                )
                target = m[idx] if pruned else negative[idx]
                nnz = int((estimate > 0).sum())
                both = int(((estimate > 0) & (target > 0)).sum())
                truth = int((target > 0).sum())
                rows.append(
                    {
                        "cohort": group,
                        "arm": arm,
                        "threshold": pruned,
                        "n": len(idx),
                        "estimate_count": nnz,
                        "actual_count": truth,
                        "both": both,
                        "precision": both / max(nnz, 1),
                        "recall": both / max(truth, 1),
                        "relative_l2": np.sqrt(sum2(estimate - target).sum() / sum2(target).sum()),
                        "mass_ratio": estimate.sum() / target.sum(),
                    }
                )
    write_rows(OUT / name / "recovery-sample.csv", rows)
    info = {
        "seed": 186413,
        "random": 256,
        "popular": 64,
        "distinct": len(ids),
        "ordered_item_hash": array_hash(warm[np.r_[random, top]]),
        "largest_float32_gap": max_gap,
        "rounding_count": int(changed.sum()),
        "stationary_max_error": float(abs(gaps).max()),
        "raw_recovery_max_error": float(abs(check - negative).max()),
        "raw_optimum_limit": float(precision[:, 3].max()),
        "cropped_optimum_limit": float(stats[:, 3].max()),
        "median_iterations": float(np.median(stats[:, 1])),
        "max_iterations": float(stats[:, 1].max()),
        "max_displacement_ratio": float(
            np.max(np.divide(lhs, rhs, out=np.zeros_like(lhs), where=rhs > 1e-20))
        ),
    }
    save_json(OUT / name / "recovery-sample.json", info)
    print(name, info, [r for r in rows if r["arm"] == "fit" and r["threshold"]], flush=True)


def full(name):
    """Keep conditional first-step and converged coefficients at exactly the native threshold."""
    t = time.monotonic()
    x, _ = base_data(name)
    xt = x.T.tocsr()
    bank = training_model(name)
    cutoff = float(abs(bank.data).min())
    q = bank.T.tocsr().maximum(0)
    q.eliminate_zeros()
    m = -bank.minimum(0)
    m.eliminate_zeros()
    results = {"first": [], "fit": []}
    statistics = []
    for a in range(0, x.shape[1], 160):
        end = min(a + 160, x.shape[1])
        ids = np.arange(a, end)
        first, opt, stats = recover(xt, ids, q[a:end])
        statistics.append(stats)
        for key, arr in (("first", first), ("fit", opt)):
            values = arr.astype(np.float32)
            values[values < cutoff] = 0
            results[key].append(sparse.csr_matrix(values))
        if a % 4000 == 0:
            print(name, end, round(time.monotonic() - t, 1), flush=True)
    stats = np.concatenate(statistics)
    rec = {
        "cutoff": cutoff,
        "iterations_max": int(stats[:, 1].max()),
        "iterations_mean": float(stats[:, 1].mean()),
        "max_optimum_limit": float(stats[:, 3].max()),
        "n_active": int(stats[:, 0].sum()),
        "matrix": array_hash(bank.indptr, bank.indices, bank.data),
    }
    for key in ("first", "fit"):
        estimate = sparse.vstack(results.pop(key), format="csc").T.tocsr()
        assert not estimate.multiply(q.T).nnz and not estimate.diagonal().any()
        estimate.sort_indices()
        error = estimate.astype(float) - m
        both = estimate.multiply(m).nnz
        path = CACHE / name / f"nnls-{key}.npz"
        sparse.save_npz(path, estimate)
        rec[key] = {
            "nnz": int(estimate.nnz),
            "common": both,
            "recall": both / m.nnz,
            "precision": both / estimate.nnz,
            "relative_l2": float(np.linalg.norm(error.data) / np.linalg.norm(m.data.astype(float))),
            "mass_ratio": estimate.data.sum(dtype=float) / m.data.sum(dtype=float),
            "sha256": digest(path),
        }
    save_json(OUT / name / "recovery.json", rec)
    print(name, rec, "total", round(time.monotonic() - t, 1), flush=True)


def check():
    rng = np.random.default_rng(7295)
    for n, m in [(17, 24), (40, 15), (23, 18)]:
        x = sparse.csr_matrix((rng.random((n, m)) < 0.38).astype(float))
        for ridge in (1, 9, 256):
            b = exact(x, np.arange(m), ridge)
            q = np.maximum(0, b)
            _, sol, _ = recover(x.T.tocsr(), np.arange(m), sparse.csr_matrix(q), ridge)
            np.testing.assert_allclose(sol, np.maximum(0, -b), atol=1e-9)
            # Validate the cropped model against independent dense active constraints.
            from scipy.optimize import nnls

            q[q < np.quantile(q, 0.86)] = 0
            _upper, sol, _ = recover(x.T.tocsr(), np.arange(m), sparse.csr_matrix(q), ridge)
            design = np.vstack([x.toarray(), np.sqrt(ridge) * np.eye(m)])
            for j in range(m):
                keep = (q[j] == 0) & (np.arange(m) != j)
                y = x @ q[j] - x[:, j].toarray().ravel()
                ref = nnls(design[:, keep], np.r_[y, np.zeros(m)])[0]
                np.testing.assert_allclose(sol[j, keep], ref, atol=2e-9)
    print("Exact columns and cropped active-set NNLS agree with independent dense solutions.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", choices=("check", "sample", "full"))
    parser.add_argument("names", nargs="*", default=[])
    args = parser.parse_args()
    if args.job == "check":
        check()
    else:
        for name in args.names or TASKS:
            assert name in TASKS
            (sample if args.job == "sample" else full)(name)
