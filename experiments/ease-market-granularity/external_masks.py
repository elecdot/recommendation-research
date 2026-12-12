"""Check whether a market average conditional on positive support transfers beyond Yelp."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from common import (
    CACHE,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    read,
    save_arrays,
    save_json,
)
from context import TASKS, context, development
from external_fit import reference_table
from geo_cohorts import PLATFORMS, training
from margins import digest_matrix
from markets import kernel, randomize, seed_for
from metrics import rank, sweep
from nulls import fit_bank
from operating import selected
from references import read_table
from resolution import conditional, corrected, shared
from resolution_fits import positive_cells
from stress import LEVELS, nominate
from study import write_rows
from tables import GroupTable, empirical_cell_mean, item_classes


def mask_one(name, source, chain):
    root = OUT / name
    folder = CACHE / name / f"reference-{source}"
    dest = folder / f"positive-{chain}.npz"
    old = load(root / "market.json")
    length = old["length"]
    study = old["study"] + 1000 * int(source == "extra")
    r = next(
        v
        for v in read(root / f"{source}-fits.csv")
        if int(v["length"]) == length and int(v["chain"]) == chain
    )
    assert int(r["seed"]) == seed_for(study, chain) and r["start"] == "margins"
    log = dest.with_suffix(".json")
    if log.exists():
        row = load(log)
        assert (
            digest(dest) == row["file"]
            and row["chain"] == chain
            and row["source"] == source
            and row["negative_table"] == r["table_sha256"]
        )
        return row
    x, market = training(name)
    groups, pairs, _ = item_classes(x.getnnz(axis=0), market)
    graph, _ = randomize(x, market, int(r["seed"]), length)
    assert digest_matrix(graph) == r["graph_sha256"]
    bank, info = fit_bank(graph)
    p = bank.maximum(0)
    p.eliminate_zeros()
    m = -bank.minimum(0)
    m.eliminate_zeros()
    assert m.nnz == int(r["negative"]) and info["retained"] == int(r["retained"])
    cell = empirical_cell_mean(m, groups)
    actual = read_table(folder / f"{chain}-{length}.npz", pairs)
    assert array_hash(actual) == r["table_sha256"]
    np.testing.assert_allclose(cell.table, actual, rtol=3e-6, atol=1e-10)
    counts = positive_cells(p, groups)
    save_arrays(dest, counts=counts)
    row = {
        "source": source,
        "chain": chain,
        "negative_table": r["table_sha256"],
        "training": r["graph_sha256"],
        "file": digest(dest),
        "support": int(counts.sum()),
        "max_abs": float(np.max(abs(cell.table - actual))),
    }
    save_json(log, row)
    return row


def inventory(name):
    for source, n in (("market", 4), ("extra", 16)):
        for i in range(n):
            yield name, source, i


def collect(workers):
    kernel()
    records = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        jobs = {pool.submit(mask_one, *s): s for name in ("bright", "fsq") for s in inventory(name)}
        for task in as_completed(jobs):
            value = task.result()
            records.append((jobs[task], value))
            print(jobs[task], value["max_abs"], flush=True)
    for name in PLATFORMS:
        r = [value for s, value in sorted(records) if s[0] == name]
        write_rows(OUT / name / "conditioned-fits.csv", r)


def models(ctx):
    if ctx.name == "yelp":
        _, n0, _, _ = shared()
        yield "market", n0, corrected(n0, ctx.sc.positive)
        return
    archive = read(OUT / ctx.name / "conditioned-fits.csv")
    codes = ctx.encoder.codes("exact")
    for source, num in (("market", 4), ("extra", 16)):
        counts = None
        for i in range(num):
            path = CACHE / ctx.name / f"reference-{source}" / f"positive-{i}.npz"
            rec = next(r for r in archive if r["source"] == source and int(r["chain"]) == i)
            assert digest(path) == rec["file"]
            with np.load(path) as f:
                if counts is None:
                    counts = f["counts"].astype(np.int64)
                else:
                    counts += f["counts"]
        ng = GroupTable(codes, reference_table(ctx.name, source), True)
        n0 = conditional(ng, counts, num)
        del counts, ng
        yield source, n0, corrected(n0, ctx.sc.positive)


def responses(ctx, fold, x0, gate):
    from context import features

    for h, y, p, e, d, m, off in features(ctx, fold):
        mu = x0.score(h)
        masked = mu + (h @ gate.explicit).toarray()
        yield y, off, (mu - d, masked - d)


def tune(name):
    ctx = context(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    n, m = len(screen.sample), len(valid.sample)
    selectors = {}
    for bank, x0, gate in models(ctx):

        def compute(fold, params, reference=x0, arm=gate):
            events = [[], []]
            for y, base, axes in responses(ctx, fold, reference, arm):
                for j, v in enumerate(axes):
                    events[j].append(sweep(base, v, params[j], y)[:, :, 0])
            return [np.concatenate(g).mean(0) for g in events]

        first = compute(screen, [LEVELS, LEVELS])
        options = [nominate(LEVELS, a) for a in first]
        cutoff = compute(valid, options)
        for i, key in enumerate(("nzero", "nplus")):
            values = dict(zip(options[i], cutoff[i]))
            rows = []
            for b, a in zip(LEVELS, first[i]):
                v = values.get(b)
                rows.append(
                    {
                        "b": b,
                        "screen": a,
                        "validation": v,
                        "pooled": (n * a + m * v) / (n + m) if v is not None else None,
                    }
                )
            best = max(
                (r for r in rows if r["pooled"] is not None),
                key=lambda q: (q["pooled"], -abs(q["b"]), -q["b"]),
            )
            selectors[key + "_" + bank] = {"winner": best, "scores": rows}
            print(name, key, bank, best, flush=True)
    save_json(
        OUT / name / "conditioned.json",
        {"folds": [fold_hash(screen), fold_hash(valid)], "choices": selectors},
    )


def evaluate(ctx, fold):
    config = load(OUT / ctx.name / "conditioned.json")["choices"]
    events = {}
    b = selected(ctx.name, "full")
    for bank, x0, gated in models(ctx):
        for y, base, axes in responses(ctx, fold, x0, gated):
            for label, v in zip(("nzero", "nplus"), axes):
                k = label + "_" + bank
                for prefix, t in (
                    ("common_", b),
                    ("ref_", config[k]["winner"]["b"]),
                    ("historic_", 1.75),
                ):
                    events.setdefault(prefix + k, []).append(rank(base + np.float32(t) * v, y))
    return {k: np.concatenate(r) for k, r in events.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("collect", "tune"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--names", nargs="+", choices=TASKS, default=TASKS)
    args = parser.parse_args()
    if args.action == "collect":
        collect(args.workers)
    else:
        for name in args.names:
            tune(name)
