"""Two-end aggregation with explicit positive-support and small-block controls."""

import argparse
import ctypes
import os
import subprocess
from functools import cache

import numpy as np
from calibration import SLOPES
from common import (
    CACHE,
    HERE,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    save_arrays,
    save_json,
)
from context import TASKS, context, development, features
from metrics import sweep
from scipy import sparse
from study import write_rows

LABELS = ("A", "T", "Q", "add", "product", "drop", "balance", "large")
KEYS = ("octave", "backoff", "visits-64", "exact")
NAMES = (
    "codes",
    "size",
    "rptr",
    "rid",
    "r",
    "l",
    "l_bal",
    "l_large",
    "cptr",
    "cid",
    "c",
    "c_bal",
    "aptr",
    "aid",
    "a",
)


@cache
def engine():
    src = HERE / "two_sides.cpp"
    path = CACHE / f"two-sides-{digest(src)[:16]}.so"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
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
    fn = ctypes.CDLL(str(path)).two_sides
    fn.argtypes = [ctypes.c_int] * 3 + [ctypes.c_void_p] * 20
    fn.restype = None
    return fn


def zero_indices(p, codes, r, c):
    """Recover only forbidden slots with two nonzero margins, without dense item pairs."""
    n, t = r.shape
    rkey = np.repeat(np.arange(n, dtype=np.int64), np.diff(r.indptr)) * t + r.indices
    ckey = np.repeat(np.arange(t, dtype=np.int64), np.diff(c.indptr)) * n + c.indices
    ids = np.arange(n, dtype=np.int32)
    pos = p.tocoo(copy=False)
    i = np.r_[pos.row, ids[codes >= 0]]
    j = np.r_[pos.col, ids[codes >= 0]]
    assert np.min(codes[i]) >= 0 and np.min(codes[j]) >= 0
    rquery = i.astype(np.int64) * t + codes[j]
    cquery = codes[i].astype(np.int64) * n + j
    loc1 = np.searchsorted(rkey, rquery).clip(max=len(rkey) - 1)
    loc2 = np.searchsorted(ckey, cquery).clip(max=len(ckey) - 1)
    keep = (rkey[loc1] == rquery) & (ckey[loc2] == cquery)
    return loc1[keep], loc2[keep]


def fit(sc, codes, max_rounds=64):
    active = np.flatnonzero(codes >= 0)
    sizes = np.bincount(codes[active])
    num = len(sizes)
    mem = sparse.csr_matrix(
        (np.ones(len(active)), (active, codes[active])), shape=(len(codes), num)
    )
    m = sc.negative
    r = (m @ mem).tocsr()
    c = (mem.T @ m).tocsr()
    a = (mem.T @ r).tocsr()
    for v in (r, c, a):
        v.sort_indices()
    lookup = np.full(num * num, -1, dtype=np.int32)
    ar = np.repeat(np.arange(num), np.diff(a.indptr))
    lookup[num * ar + a.indices] = np.arange(a.nnz)
    kr = lookup[num * np.repeat(codes, np.diff(r.indptr)) + r.indices]
    kc = lookup[num * np.repeat(np.arange(num), np.diff(c.indptr)) + codes[c.indices]]
    del lookup
    assert min(kr.min(), kc.min()) >= 0
    rc, cc = np.bincount(kr), np.bincount(kc)
    mass = a.data
    np.testing.assert_allclose(np.bincount(kr, weights=r.data), mass, rtol=2e-12)
    np.testing.assert_allclose(np.bincount(kc, weights=c.data), mass, rtol=2e-12)
    l = r.data / mass[kr]
    ix, jx = zero_indices(sc.positive, codes, r, c)
    np.testing.assert_array_equal(kr[ix], kc[jx])

    # Row i, destination class h moves only within the corresponding non-empty block.
    def allowed(y, from_idx, to_idx, b_from, b_to):
        totals = np.bincount(b_from, weights=y)
        denom = totals[b_to] - np.bincount(to_idx, weights=y[from_idx], minlength=len(b_to))
        assert np.min(denom) > 0
        return denom

    def discrepancy(k, x):
        return np.abs(k - x).sum() / mass.sum()

    right = c.data.copy()
    denom = allowed(right, jx, ix, kc, kr)
    erased = discrepancy(r.data, l * denom)
    for it in range(max_rounds):
        left = r.data / denom
        new = allowed(left, ix, jx, kr, kc)
        right = c.data / new
        denom = allowed(right, jx, ix, kc, kr)
        gap = discrepancy(r.data, left * denom)
        if gap <= 1e-7:
            break
    assert np.all(np.isfinite(left)) and np.all(np.isfinite(right))
    # Rescale separately within each block. This does not change any product.
    norm = np.bincount(kr, weights=left)
    left /= norm[kr]
    right *= norm[kc]
    lf, rf = (z.astype(np.float32).astype(float) for z in (left, right))
    row_check = lf * allowed(rf, jx, ix, kc, kr)
    col_check = rf * allowed(lf, ix, jx, kr, kc)
    after = max(discrepancy(r.data, row_check), discrepancy(c.data, col_check))
    worst = max(np.max(abs(row_check / r.data - 1)), np.max(abs(col_check / c.data - 1)))
    min_side = np.minimum(rc, cc)
    keep = min_side >= 8
    stats = {
        "groups": int(num),
        "source_margins": int(r.nnz),
        "target_margins": int(c.nnz),
        "active_blocks": len(mass),
        "forced_mass": float(mass[min_side == 1].sum() / mass.sum()),
        "large_mass": float(mass[keep].sum() / mass.sum()),
        "potential": int((rc * cc).sum()),
        "forbidden_active": len(ix),
        "rounds": it + 1,
        "unfitted_removed": float(erased),
        "row_gap": float(gap),
        "packed_gap": float(after),
        "worst_relative_margin": float(worst),
        "arrays_bytes": 6 * (r.nnz + c.nnz) + 4 * (len(codes) + num + 2) + 2 * len(codes),
    }
    a_values = a.data / sizes[ar] / sizes[a.indices]
    arrays = [
        codes,
        sizes,
        r.indptr,
        r.indices,
        r.data,
        l,
        left,
        left * keep[kr],
        c.indptr,
        c.indices,
        c.data,
        right,
        a.indptr,
        a.indices,
        a_values,
    ]
    packing = {
        k: np.ascontiguousarray(
            v, np.float32 if k in ("a", "r", "l", "l_bal", "l_large", "c", "c_bal") else np.int32
        )
        for k, v in zip(NAMES, arrays)
    }
    return packing, stats


def score(state, p, h):
    vals = [state[k] for k in NAMES]
    buf = [h.indptr, h.indices, *vals[:2], p.indptr, p.indices, *vals[2:]]
    assert len(buf) == 19 and all(
        v.flags.c_contiguous and v.dtype in (np.int32, np.float32) for v in buf
    )
    assert (
        h.has_canonical_format and p.has_canonical_format and h.shape[1] == p.shape[0] == p.shape[1]
    )
    output = np.zeros((len(LABELS), *h.shape), dtype=np.float32)
    engine()(*h.shape, len(state["size"]), *(v.ctypes.data for v in buf), output.ctypes.data)
    return output


def choose(ctx, state, screen, valid):
    def evaluate(fold, grids):
        results = [[] for _ in LABELS]
        for h, y, _, _, d, _, off in features(ctx, fold):
            for i, x in enumerate(score(state, ctx.sc.positive, h)):
                results[i].append(sweep(off, x - d, grids[i], y)[:, :, 0])
        return [np.concatenate(v).mean(0) for v in results]

    grid = sorted(
        set(SLOPES)
        | {-128.0, -64.0, -32.0, -24.0, -20.0, -12.0, 12.0, 20.0, 24.0, 32.0, 64.0, 128.0}
    )
    first = evaluate(screen, [grid] * len(LABELS))
    finalists = []
    for scores in first:
        order = sorted(range(len(grid)), key=lambda j: (-scores[j], abs(grid[j]), grid[j]))
        group = {0.0, 1.75, *(grid[j] for j in order[:3])}
        for sign in (-1, 1):
            group.add(next(grid[j] for j in order if sign * grid[j] > 0))
        finalists.append(sorted(group))
    second = evaluate(valid, finalists)
    n, m = len(screen.sample), len(valid.sample)
    results = {}
    for name, s, k, v in zip(LABELS, first, finalists, second):
        other = dict(zip(k, v))
        rows = []
        for b, z in zip(grid, s):
            t = other.get(b)
            pool = (n * z + m * t) / (n + m) if t is not None else None
            rows.append({"b": b, "screen": z, "validation": t, "pooled": pool})
        w = max(
            (r for r in rows if r["pooled"] is not None),
            key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]),
        )
        results[name] = {"winner": w, "scores": rows}
    return results


def path_for(name, key):
    return CACHE / name / "blocks" / f"{key}.npz"


def read_state(ctx, key):
    path = path_for(ctx.name, key)
    log = load(OUT / ctx.name / "blocks" / f"{key}.json")
    assert digest(path) == log["file"] and log["classes"] == array_hash(ctx.encoder.codes(key))
    with np.load(path) as f:
        state = dict(f)
    return state, log


def train(name):
    ctx = context(name)
    screen, valid = [development(name, k) for k in ("screen", "validation")]
    rows = []
    for key in KEYS:
        path = OUT / name / "blocks" / f"{key}.json"
        if not path.exists():
            codes = ctx.encoder.codes(key)
            state, stats = fit(ctx.sc, codes)
            binary = path_for(name, key)
            save_arrays(binary, **state)
            values = choose(ctx, state, screen, valid)
            save_json(
                path,
                {
                    "key": key,
                    "stats": stats,
                    "classes": array_hash(codes),
                    "file": digest(binary),
                    "folds": [fold_hash(screen), fold_hash(valid)],
                    "choices": values,
                },
            )
        r = load(path)
        for arm, selection in r["choices"].items():
            rows.append(dict(groups_key=key, method=arm, **selection["winner"], **r["stats"]))
        print(
            name,
            key,
            r["stats"],
            [(l, round(v["winner"]["pooled"], 6)) for l, v in r["choices"].items()],
            flush=True,
        )
    write_rows(OUT / name / "two-sides.csv", rows)


def check():
    from ranking import Scorer

    rng = np.random.default_rng(88237)
    n = 77
    x = sparse.csr_matrix(rng.random((200, n)) < 0.11, dtype=np.float32)
    v = rng.normal(size=(n, n)).astype(np.float32)
    v[abs(v) < 0.93] = 0
    np.fill_diagonal(v, 0)
    labels = rng.integers(0, 4, n)
    hot = np.eye(4)[labels]
    obs = sparse.csr_matrix(rng.random((40, n)) < 0.10, dtype=np.float32)
    sc = Scorer(x, sparse.csr_matrix(v))
    data, stats = fit(sc, labels, 256)
    result = score(data, sc.positive, obs)
    mag = np.maximum(-v, 0)
    size = hot.sum(0)
    total = hot.T @ mag @ hot
    a = (total / (size[None, :] * size[:, None]))[labels][:, labels]
    r = mag @ hot
    c = hot.T @ mag
    t = (r / size)[:, labels]
    q = (c / size[:, None])[labels]
    approx = r[:, labels] * c[labels] / total[labels][:, labels]
    drop = approx.copy()
    drop[v > 0] = 0.0
    np.fill_diagonal(drop, 0.0)
    balance = drop.copy()
    for _ in range(stats["rounds"]):
        balance *= np.divide(r, balance @ hot, out=np.zeros_like(r), where=r > 0)[:, labels]
        balance *= np.divide(c, hot.T @ balance, out=np.zeros_like(c), where=c > 0)[labels]
    enough = (hot.T @ (r > 0) >= 8) & ((c > 0) @ hot >= 8)
    for k, expected in enumerate(
        [a, t, q, t + q - a, approx, drop, balance, balance * enough[labels][:, labels]]
    ):
        np.testing.assert_allclose(result[k], obs @ expected, rtol=2e-6, atol=1e-5)
    print("Two-sided aggregates and masked scaling agree with direct dense fitting.", stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", nargs="+", choices=(*TASKS, "check"))
    for name in parser.parse_args().platform:
        check() if name == "check" else train(name)
