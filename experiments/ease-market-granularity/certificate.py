"""Test finite-ridge exclusion rules on every ordered pair of warm items."""

import argparse
import time

import numpy as np
from common import OUT, RIDGE
from context import TASKS, base_data, training_model
from study import write_rows


def compute(x, bank, ridge=RIDGE, chunk=96):
    freq = x.getnnz(axis=0)
    warm = np.flatnonzero(freq)
    n = len(warm)
    x = x[:, warm].tocsr().astype(np.float64)
    d = freq[warm].astype(float)
    z = d + ridge
    b = bank[warm][:, warm].tocsr()
    cutoff = float(np.min(abs(b.data)))
    assert cutoff > 0
    p = b.maximum(0)
    p.eliminate_zeros()
    m = -b.minimum(0)
    m.eliminate_zeros()
    pos = p.astype(np.float64)
    c = (x.T @ x).tocsr()
    c.setdiag(0)
    c.eliminate_zeros()
    c.sort_indices()
    size = np.asarray(c.sum(1)).ravel()
    np.testing.assert_array_equal(size, x.T @ (x.getnnz(axis=1) - 1))
    # Conservative allowance around the float32 coefficients and threshold.
    eps = 2e-6
    low, high = cutoff * (1 - eps), cutoff * (1 + eps)
    # A pointwise majorant of full P is W+high*(11'-I).
    # Using a smaller quantity to subtract at Z ensures a strictly positive W on all Z.
    excess = pos.copy()
    excess.data = excess.data * (1 + eps) - low
    assert excess.data.min() > 0
    reverse = excess.T.tocsr()
    # For s_i=1/Omega_ii, s_i = lambda+d_i - sum_k C_ki B_ki.
    s_lower = np.maximum(
        float(ridge), z - np.asarray(c.multiply(excess).sum(0)).ravel() - high * size
    )
    assert np.all(s_lower <= z)
    stats = {
        "warm": n,
        "cutoff": cutoff,
        "positive": p.nnz,
        "negative": m.nnz,
        "warm_offdiag": n * (n - 1),
        "unknown_warm_offdiag": n * (n - 1) - p.nnz,
        "direct": c.nnz,
        "positive_direct": p.multiply(c).nnz,
        "negative_direct": m.multiply(c).nnz,
        "rho_safe": int(np.sum(size <= z)),
        "safe_entries": (size <= z).sum() * (n - 1),
        "safe_negative": m[size <= z].nnz,
        "negative_mass": m.data.sum(dtype=float),
    }
    pos_t = pos.T.tocsr()
    counts = {"reverse_positive": 0, "rho_and_reach": 0, "forward": 0, "both": 0, "both_tight": 0}
    rules = ("reachable", "above_direct", "above_threshold")
    coverage = {key: [0, 0.0, 0] for key in rules}
    max_error = -np.inf
    for a in range(0, n, chunk):
        end = min(a + chunk, n)
        r = slice(a, end)
        diag = (np.arange(end - a), np.arange(a, end))
        # Both sides of C times W, storing just this block of candidate bounds.
        fwd = (c[r] @ excess).toarray(order="C")
        rev = (reverse[r] @ c).toarray(order="C")
        direct = c[r].toarray(order="C")
        free = pos[r].toarray() == 0
        free[diag] = False
        rev_p = pos_t[r].toarray() != 0
        neg = m[r].tocoo()
        edge = (neg.row, neg.col)
        assert np.all(free[edge]) and not rev_p[edge].any()
        counts["reverse_positive"] += np.count_nonzero(free & rev_p)
        # The first certificate uses the zero pattern only and no numerical values.
        unreachable = (fwd == 0) & (size[r, None] <= z[r, None])
        counts["rho_and_reach"] += np.count_nonzero(unreachable & free)
        assert not np.any(unreachable[edge])
        available = (c[r] @ pos).toarray(order="C")
        for rule, ok in zip(
            rules, (fwd > 0, available > direct, available - direct >= cutoff * z[r, None])
        ):
            selected = ok[edge]
            coverage[rule][0] += int(np.sum(selected))
            coverage[rule][1] += neg.data[selected].sum(dtype=float)
            coverage[rule][2] += np.count_nonzero(ok & free)
        del available, unreachable
        fwd += high * size[r, None]
        rev += high * size[None, :]
        direct *= 1 + high
        fwd -= direct
        rev -= direct
        # Reverse loose bound uses lambda/(lambda+d_j) <= Omega_jj/Omega_ii.
        forward = (fwd < low * z[r, None]) | rev_p
        both = forward | (rev < low * ridge)
        tight = forward | (rev < low * s_lower[r, None])
        counts["forward"] += np.count_nonzero(forward & free)
        counts["both"] += np.count_nonzero(both & free)
        counts["both_tight"] += np.count_nonzero(tight & free)
        assert not np.any(tight[edge])
        upper = np.minimum(fwd[edge] / z[a + neg.row], rev[edge] / s_lower[a + neg.row])
        max_error = max(max_error, float(np.max(neg.data - upper, initial=-np.inf)))
    assert max_error <= eps * float(m.data.max())
    assert counts["both_tight"] >= counts["both"] >= counts["forward"] >= counts["rho_and_reach"]
    summary = {
        **stats,
        **{"excluded_" + k: v for k, v in counts.items()},
        "max_retained_minus_upper": max_error,
    }
    checks = [
        {
            "criterion": k,
            "kept_edges": cnt,
            "edge_fraction": cnt / m.nnz,
            "kept_mass": mass,
            "mass_fraction": mass / stats["negative_mass"],
            "possible": possible,
        }
        for k, (cnt, mass, possible) in coverage.items()
    ]
    return summary, checks


def check():
    from scipy import sparse

    rng = np.random.default_rng(8921903)
    for n, m in ((73, 31), (12, 43), (40, 40)):
        design = sparse.csr_matrix((rng.random((n, m)) < 0.19).astype(np.float32))
        for ridge in (1, 17, 256):
            inverse = np.linalg.inv((design.T @ design).toarray().astype(float) + ridge * np.eye(m))
            b = (-inverse / np.diag(inverse)).astype(np.float32)
            np.fill_diagonal(b, 0)
            b[abs(b) < np.quantile(abs(b), 0.57)] = 0
            clipped = sparse.csr_matrix(b)
            if np.min(b) < 0:
                a, _c = compute(design, clipped, ridge, 13)
                assert a["excluded_both_tight"] <= a["unknown_warm_offdiag"] - a["negative"]
    print("Support certificates retain every negative entry on the dense toy oracles.")


def train(name):
    x, _ = base_data(name)
    bank = training_model(name)
    start = time.monotonic()
    row, charges = compute(x, bank)
    print(name, row, charges, "elapsed", time.monotonic() - start, flush=True)
    write_rows(OUT / name / "exclusion.csv", [row])
    write_rows(OUT / name / "reachability.csv", charges)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="+", choices=(*TASKS, "check"))
    for name in parser.parse_args().data:
        check() if name == "check" else train(name)
