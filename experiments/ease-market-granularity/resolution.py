"""Conditional on positive support, what remains of the fixed empirical pairing gain?"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import cache
from multiprocessing import get_context

import numpy as np
from arms import Branch, group_branch, groups_for, pool_small
from common import (
    digest,
    fold_hash,
    load,
    read,
    save_arrays,
    save_json,
    yelp_train,
)
from exposure import ORDERS, Projector, engine, pieces
from metrics import binomial, paired
from range_rank import components
from ranking import Scorer
from references import pair_counts
from resolution_fits import MASK, RES, START, STOP, positive_cells
from scipy import sparse
from scipy.stats import beta
from study import write_rows
from tables import GroupTable, degree_reference, empirical_cell_mean, market_reference
from worlds import RESULT, WORK, checked_length, cohort, training

PAIRS = (
    ("M", "off"),
    ("N", "off"),
    ("Q", "off"),
    ("Qplus", "off"),
    ("Aplus", "off"),
    ("Nplus", "off"),
    ("M", "Q"),
    ("M", "Qplus"),
    ("M", "Q0"),
    ("Qplus", "Q"),
    ("Q0", "Q"),
    ("Q0", "Qplus"),
    ("M", "A"),
    ("M", "Aplus"),
    ("M", "A0"),
    ("Aplus", "A"),
    ("A0", "Aplus"),
    ("M", "N"),
    ("M", "Nplus"),
    ("M", "N0"),
    ("M", "Nplus1"),
    ("M", "Nplus2"),
    ("Nplus", "N"),
    ("N0", "Nplus"),
    ("Aplus", "Nplus"),
    ("Qplus", "Aplus"),
    ("M", "backplus"),
    ("M", "back"),
    ("backplus", "back"),
    ("Qplus", "backplus"),
)
PRIMARY = ("M-Q", "M-Qplus", "M-Nplus")


def conditional(table, counts, n=1):
    """Off-diagonal cells including implicit zeros. Empty complements are exactly zero."""
    sizes = np.bincount(table.codes[table.codes >= 0])
    possible = pair_counts(sizes) * n
    denom = possible - counts
    assert denom.min() >= 0 and np.all(table.table[denom == 0] == 0)
    values = np.divide(
        table.table * possible, denom, where=denom > 0, out=np.zeros_like(table.table, dtype=float)
    )
    np.testing.assert_allclose(values * denom, table.table * possible, rtol=1e-10, atol=1e-12)
    return GroupTable(table.codes, values.astype(np.float32), True)


def corrected(table, support):
    assert table.target_groups
    cols = table.codes[support.indices]
    rows = table.codes[np.repeat(np.arange(support.shape[0]), np.diff(support.indptr))]
    assert np.min(cols) >= 0 and np.min(rows) >= 0
    values = -table.table[rows, cols]
    m = sparse.csr_matrix(
        (values, support.indices.copy(), support.indptr.copy()), shape=support.shape
    )
    m.eliminate_zeros()
    return Branch(table, m)


@cache
def shared():
    x, market = yelp_train()
    freq = x.getnnz(axis=0)
    length = checked_length("training")
    counts = []
    archive = read(RES / "support.csv")
    for i in range(8):
        path = MASK / f"{i}.npz"
        assert digest(path) == archive[i]["file"] and i == int(archive[i]["chain"])
        with np.load(path) as data:
            counts.append(data["counts"])
    n = market_reference(freq, market, length)
    n0 = conditional(n, np.sum(counts, axis=0), 8)
    halves = []
    for a in (0, 4):
        arm = market_reference(freq, market, length, tuple(range(a, a + 4)))
        halves.append(conditional(arm, np.sum(counts[a : a + 4], axis=0), 4))
    return n, n0, halves, Projector(market, freq)


def models(sc):
    n, n0, halves, _ = shared()
    p = sc.positive
    codes = n.codes
    a = empirical_cell_mean(sc.negative, codes)
    a0 = conditional(a, positive_cells(p, codes))
    q = group_branch(sc, codes, weighted=False)
    qplus = group_branch(sc, codes, weighted=False, reuse=True)
    coarse = pool_small(groups_for("both", sc.freq, yelp_train()[1]), sc.freq)
    return {
        "N": n,
        "N0": n0,
        "Nplus": corrected(n0, p),
        "Nplus1": corrected(halves[0], p),
        "Nplus2": corrected(halves[1], p),
        "A": a,
        "A0": a0,
        "Aplus": corrected(a0, p),
        "Q": q,
        "Q0": qplus.groups,
        "Qplus": qplus,
        "back": group_branch(sc, coarse),
        "backplus": group_branch(sc, coarse, reuse=True),
    }


def score(sc, fold):
    tables = models(sc)
    project = shared()[-1]
    rec = load(RESULT / "screen/00-pilot.json")
    a, c, _ = rec["selection"]["primary"]["degree"]
    gamma = np.float32(c * rec["scale"])
    result = defaultdict(list)
    offset = 0
    for p, e, _, _, y, m, d in components(sc, fold, degree_reference(sc), rec["scale"]):
        h = fold.h[offset : offset + len(p)]
        off = p + np.float32(a) * e + gamma * d
        result["off"].append(project.score(off, y))
        result["M"].append(project.score(off + 1.75 * (m - d), y))
        for label, op in tables.items():
            result[label].append(project.score(off + 1.75 * (op.score(h) - d), y))
        offset += len(p)
    return {k: np.concatenate(v) for k, v in result.items()}


def evaluate(w):
    folder = WORK / str(w)
    x, bank = training(w)
    np.testing.assert_array_equal(x.getnnz(axis=0), yelp_train()[0].getnnz(axis=0))
    sc = Scorer(x, bank)
    fold = cohort(w, "assessment")
    values = score(sc, fold)
    if w < START:
        with np.load(folder / "events-pilot.npz") as f:
            for label in ("off", "M", "N", "Q", "A"):
                np.testing.assert_allclose(
                    values[label][:, 0, 0], f["fixed_" + label][:, 1], rtol=0, atol=3e-13
                )
        with np.load(WORK / str(w or 1) / "cross.npz") as f:
            branch = "simulated_simulated" if w else "real_real"
            np.testing.assert_allclose(
                values["Qplus"][:, 0, 0] - values["off"][:, 0, 0],
                f[branch][:, 3],
                atol=3e-13,
                rtol=0,
            )
    path = folder / "resolution.npz"
    save_arrays(path, **values)
    save_json(path.with_suffix(".json"), {"world": w, "scores": digest(path), **fold_hash(fold)})
    return w


def threshold(v, observed):
    count = int(np.sum(v >= observed))
    n = len(v)
    tail = 0.05 / 3
    return {
        "real": observed,
        "mean": v.mean(),
        "min": v.min(),
        "max": v.max(),
        **binomial(count, n),
        "simultaneous_lower_one": float(beta.ppf(tail, count, n - count + 1)) if count else 0.0,
        "simultaneous_upper_one": float(beta.ppf(1 - tail, count + 1, n - count))
        if count < n
        else 1.0,
    }


def raw_differences(arrays):
    out = {}
    for left, right in PAIRS:
        data = arrays[left] - arrays[right]
        for i, kind in enumerate(ORDERS):
            for part, value in pieces(data[:, i, :]).items():
                out[left + "-" + right, kind, part] = value
    return out


def aggregate():
    manifest = []
    real = []
    per_world = []
    means = defaultdict(list)
    for w in range(STOP + 1):
        path = WORK / str(w) / "resolution.npz"
        stamp = load(path.with_suffix(".json"))
        assert stamp["scores"] == digest(path) and stamp["world"] == w
        manifest.append(stamp)
        with np.load(path) as f:
            arrays = dict(f)
        for key, v in raw_differences(arrays).items():
            contrast, tie, part = key
            means[key].append(float(np.mean(v)))
            fields = {"contrast": contrast, "ties": tie, "component": part}
            if w == 0:
                real.append({**fields, **paired(v)})
            if part in ("total", "within_joint", "mapped_residual") and tie == "id":
                per_world.append(dict(world=w, **fields, delta=np.mean(v)))
    assert (
        len({r["inputs"] for r in manifest})
        == len({r["targets"] for r in manifest})
        == len(manifest)
    )
    summary = []
    freq = []
    for (contrast, tie, part), vals in means.items():
        for bank, subset in (("initial", slice(1, START)), ("fresh", slice(START, None))):
            v = np.asarray(vals[subset])
            row = paired(v, comparisons=2)
            summary.append(
                dict(
                    bank=bank,
                    contrast=contrast,
                    ties=tie,
                    component=part,
                    observed=vals[0],
                    **paired(v),
                    lo2=row["lo"],
                    hi2=row["hi"],
                )
            )
            if tie == "id" and part == "total" and contrast in PRIMARY:
                f = dict(bank=bank, contrast=contrast, **threshold(v, vals[0]))
                freq.append(f)
                print(f)
    write_rows(RES / "frequencies.csv", freq)
    write_rows(RES / "real.csv", real)
    write_rows(RES / "draws.csv", per_world)
    write_rows(RES / "summary.csv", summary)
    write_rows(RES / "assessments.csv", manifest)


def check():
    rng = np.random.default_rng(724331)
    n = 18
    cells = rng.integers(0, 4, n, dtype=np.int32)
    w = rng.integers(-2, 2, (n, n), dtype=np.int32).astype(np.float32)
    np.fill_diagonal(w, 0)
    m = sparse.csr_matrix(np.maximum(-w, 0))
    p = sparse.csr_matrix(np.maximum(w, 0))
    grouped = empirical_cell_mean(m, cells)
    cond = conditional(grouped, positive_cells(p, cells))
    actual = corrected(cond, p).score(sparse.eye(n, format="csr", dtype=np.float32))
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            ok = (
                (cells[:, None] == cells[i])
                & (cells[None, :] == cells[j])
                & (~np.eye(n, dtype=bool))
                & (w <= 0)
            )
            expected = -w[ok].mean() if w[i, j] <= 0 else 0.0
            np.testing.assert_allclose(actual[i, j], expected, rtol=2e-6)
    print("Verified positive-support conditional cell means and off-diagonal eligibility.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("check", "score", "summarize"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--range", nargs=2, type=int, default=[0, STOP])
    args = parser.parse_args()
    if args.operation == "check":
        check()
    elif args.operation == "summarize":
        aggregate()
    else:
        engine()
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn")) as pool:
            jobs = [pool.submit(evaluate, i) for i in range(args.range[0], args.range[1] + 1)]
            for job in as_completed(jobs):
                print(job.result(), flush=True)
