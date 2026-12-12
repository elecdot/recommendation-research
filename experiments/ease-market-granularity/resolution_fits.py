"""Recover the original market-reference support counts and draw the second fixed worlds."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from common import (
    OUT,
    array_hash,
    digest,
    load,
    read,
    save_arrays,
    save_json,
    yelp_train,
)
from margins import digest_matrix
from markets import kernel, randomize, seed_for
from nulls import fit_bank
from references import MARGIN_CHAINS, YELP_REF, read_table
from study import write_rows
from tables import empirical_cell_mean, item_classes
from worlds import WORK, checked_length, fit, screen_sources, training_fingerprint

RES = OUT / "resolution"
START, STOP = 25, 72
MASK = WORK.parent / "support"


def positive_cells(p, groups):
    r = p.tocoo(copy=False)
    n = int(groups.max() + 1)
    keys = groups[r.row] * n + groups[r.col]
    assert np.all(keys >= 0) and np.all(r.row != r.col)
    counts = np.bincount(keys, minlength=n * n).reshape(n, n)
    assert counts.sum() == p.nnz
    return counts.astype(np.int32)


def reference(chain):
    length = checked_length("training")
    path = MASK / f"{chain}.npz"
    meta = path.with_suffix(".json")
    orig = next(
        r
        for r in read(OUT / "market-reference-fits.csv")
        if int(r["chain"]) == chain and int(r["length"]) == length
    )
    if meta.exists():
        rec = load(meta)
        assert rec["file"] == digest(path) and rec["negative_table"] == orig["table_sha256"]
        return rec
    x, market = yelp_train()
    groups, pairs, _ = item_classes(x.getnnz(axis=0), market)
    assert int(orig["seed"]) == seed_for(10, chain) and orig["start"] == "margins"
    graph, _ = randomize(x, market, seed_for(10, chain), length)
    assert digest_matrix(graph) == orig["graph_sha256"]
    bank, stats = fit_bank(graph)
    pos = bank.maximum(0)
    pos.eliminate_zeros()
    neg = -bank.minimum(0)
    neg.eliminate_zeros()
    confirmed = empirical_cell_mean(neg, groups).table
    initial = read_table(YELP_REF / f"{chain}-{length}.npz", pairs)
    assert array_hash(initial) == orig["table_sha256"]
    np.testing.assert_allclose(confirmed, initial, rtol=3e-6, atol=1e-10)
    assert int(orig["retained"]) == stats["retained"] and int(orig["negative"]) == neg.nnz
    counts = positive_cells(pos, groups)
    save_arrays(path, counts=counts)
    rec = {
        "chain": chain,
        "graph": orig["graph_sha256"],
        "negative_table": orig["table_sha256"],
        "positive": pos.nnz,
        "negative": neg.nnz,
        "max_abs_error": float(np.max(abs(confirmed - initial))),
        "file": digest(path),
    }
    save_json(meta, rec)
    return rec


def run(operation, workers, lo, hi):
    assert load(OUT / "worlds/screen-lock.json")["source"] == screen_sources()
    kernel()
    first, last, func = (
        (0, len(MARGIN_CHAINS) - 1, reference) if operation == "support" else (START, STOP, fit)
    )
    lo = first if lo is None else lo
    hi = last if hi is None else hi
    assert first <= lo <= hi <= last
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        jobs = {pool.submit(func, i): i for i in range(lo, hi + 1)}
        for f in as_completed(jobs):
            f.result()
            print(operation, jobs[f], flush=True)
    if lo != first or hi != last:
        return
    rows = []
    for i in range(first, last + 1):
        if operation == "support":
            row = load(MASK / f"{i}.json")
            assert row["file"] == digest(MASK / f"{i}.npz")
        else:
            row = load(WORK / str(i) / "fit.json")
            assert row.pop("source") == training_fingerprint()
            assert row["world"] == i and row["seed"] == seed_for(20, i)
        rows.append(row)
    if operation == "worlds":
        old = read(OUT / "worlds/training.csv")
        assert len({r["graph_sha256"] for r in rows + old}) == STOP
        assert len({seed_for(k, i) for i in range(1, STOP + 1) for k in (20, 21, 22)}) == 3 * STOP
    RES.mkdir(parents=True, exist_ok=True)
    write_rows(RES / f"{operation}.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("support", "worlds"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--range", nargs=2, type=int, default=[None, None])
    args = parser.parse_args()
    run(args.operation, args.workers, *args.range)
