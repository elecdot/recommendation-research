"""Matched screening under fixed user-by-market and item margins."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import cache
from multiprocessing import get_context

import numpy as np
from common import (
    CACHE,
    HERE,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    local_sources,
    save_arrays,
    save_json,
    yelp_bank,
    yelp_cohorts,
    yelp_train,
)
from margins import digest_matrix
from markets import randomize, seed_for
from nulls import fit_bank
from range_rank import evaluate, kernel
from ranking import Scorer
from scipy import sparse
from scoring import library
from screen import formula, pick
from study import write_rows
from tables import degree_reference
from workspace import rules

WORK = CACHE / "yelp/worlds"
RESULT = OUT / "worlds"
BANKS = ("pilot", "margins")
SIZE = 24


def training_fingerprint():
    return local_sources("common.py", "markets.py", "trade.cpp")


def checked_length(name):
    gate = load(OUT / "stability" / f"{name}.json")
    if not gate["passed"]:
        raise RuntimeError(f"Unresolved chain-length discrepancy: {name}")
    return gate["length"]


def fit(world):
    folder = WORK / str(world)
    path = folder / "fit.json"
    length = checked_length("training")
    x, market = yelp_train()
    signature = {
        "world": world,
        "length": length,
        "seed": seed_for(20, world),
        "market_sha256": array_hash(market),
        "source": training_fingerprint(),
    }
    if path.exists():
        rec = load(path)
        assert all(rec[k] == v for k, v in signature.items())
        assert digest(folder / "bank.npz") == rec["bank_sha256"]
        return rec
    graph, motion = randomize(x, market, signature["seed"], length)
    bank, meta = fit_bank(graph)
    folder.mkdir(exist_ok=True, parents=True)
    sparse.save_npz(folder / "train.npz", graph)
    sparse.save_npz(folder / "bank.npz", bank)
    rec = {
        **signature,
        **meta,
        "graph_sha256": digest_matrix(graph),
        "bank_sha256": digest(folder / "bank.npz"),
        "trades": sum(r["attempts"] for r in motion),
        "changed": sum(r["changed"] for r in motion),
    }
    save_json(path, rec)
    return rec


def training(world):
    if world == 0:
        return yelp_train()[0], yelp_bank()
    folder = WORK / str(world)
    rec = load(folder / "fit.json")
    x = sparse.load_npz(folder / "train.npz")
    assert (
        digest_matrix(x) == rec["graph_sha256"]
        and digest(folder / "bank.npz") == rec["bank_sha256"]
    )
    return x, sparse.load_npz(folder / "bank.npz")


@cache
def cohort(world, role):
    idx = ("screen", "assessment").index(role)
    observed = yelp_cohorts()[idx]
    if world == 0:
        return observed
    market = yelp_train()[1]
    length = checked_length("evaluation")
    union = (observed.h + observed.y).tocsr()
    generated, _ = randomize(union, market, seed_for(21 + idx, world), length, history=observed.h)
    return generated


def screen_model(sc, fold, table, scale):
    grid = rules("candidates")
    values = evaluate(sc, fold, table, scale, grid)[0][:, 0]
    scored = {r: float(v) for r, v in zip(grid, values)}
    curve = {}
    for radius in (5, 8, 16, 32, 64, 128):
        choices = pick(scored, {r for r in scored if max(abs(r[0]), abs(r[1])) <= radius})
        curve[radius] = {
            family: {"rule": r, "value": scored[tuple(r)]} for family, r in choices.items()
        }

    def steady(lo, mid, hi):
        return all(
            curve[b][family]["value"] - curve[a][family]["value"] <= 0.0002
            for a, b in ((lo, mid), (mid, hi))
            for family in ("degree", "full")
        )

    if not steady(32, 64, 128):
        extra = sorted(formula((256, 512)))
        other = evaluate(sc, fold, table, scale, extra)[0][:, 0]
        scored.update({r: float(v) for r, v in zip(extra, other)})
        for radius in (256, 512):
            candidate = pick(scored, {r for r in scored if max(abs(r[0]), abs(r[1])) <= radius})
            curve[radius] = {
                family: {"rule": r, "value": scored[tuple(r)]} for family, r in candidate.items()
            }
    winner = {}
    for key, radius in (("primary", 128), ("tail", max(curve))):
        selected = curve[radius]
        a, c, _ = selected["degree"]["rule"]
        bs = sorted({b for x, y, b in scored if (x, y) == (a, c)})
        direct = [(a, c * scale, b) for b in bs]
        native = evaluate(sc, fold, table, scale, direct, native=True)[0][:, 0]
        j = max(range(len(bs)), key=lambda k: (native[k], -abs(bs[k])))
        winner[key] = {
            "degree": selected["degree"]["rule"],
            "full": selected["full"]["rule"],
            "direct": bs[j],
            "grid_b": bs,
            "direct_scores": native.tolist(),
        }
    record = {
        "users": len(fold.sample),
        "scale": float(scale),
        "curve": curve,
        "selection": winner,
        "plateau": steady(32, 64, 128),
        "tail_plateau": steady(128, 256, 512) if 512 in curve else steady(32, 64, 128),
    }
    return record, scored


def screen_sources():
    shared = HERE.parent / "ease-background-range"
    return local_sources("common.py", "markets.py", "trade.cpp", "worlds.py", "tables.py") | {
        name: digest(shared / name)
        for name in ("range_rank.cpp", "range_rank.py", "candidates.csv", "screen.py")
    }


def screen_one(world):
    sc = Scorer(*training(world))
    fold = cohort(world, "screen")
    result = []
    for name in BANKS:
        table = degree_reference(sc, name)
        dest = WORK / str(world) / f"screen-{name}.npz"
        path = RESULT / "screen" / f"{world:02d}-{name}.json"
        signature = {
            "world": world,
            "source": screen_sources(),
            "bank": name,
            "table_sha256": array_hash(table),
            "fold": fold_hash(fold),
            "empirical_sha256": array_hash(
                sc.negative.indptr, sc.negative.indices, sc.negative.data
            ),
        }
        if path.exists():
            archived = load(path)
            assert (
                all(archived[k] == v for k, v in signature.items())
                and digest(dest) == archived["scores_sha256"]
            )
            result.append(archived)
            continue
        scale = sc.scale(table)
        selection, scores = screen_model(sc, fold, table, scale)
        save_arrays(
            dest,
            rules=np.asarray(list(scores), np.float64),
            scores=np.asarray(list(scores.values())),
        )
        record = {**signature, **selection, "scores_sha256": digest(dest)}
        if world == 0 and name == "pilot":
            old = load(HERE.parent / "ease-background-range/results/screen/yelp-pilot/lock.json")
            assert all(
                record["selection"]["primary"][k] == v for k, v in old["sets"]["finite"].items()
            )
            assert record["selection"]["primary"]["direct"] == old["direct"]["finite"]["b"]
        save_json(path, record)
        result.append(record)
        print(
            world,
            name,
            record["selection"]["primary"]["degree"],
            record["selection"]["primary"]["full"],
            flush=True,
        )
    return result


def lock():
    rows, grids, fit_records = [], {}, []
    for world in range(SIZE + 1):
        if world:
            fit_records.append(load(WORK / str(world) / "fit.json"))
        for name in BANKS:
            p = RESULT / "screen" / f"{world:02d}-{name}.json"
            rec = load(p)
            assert rec["source"] == screen_sources() and rec["world"] == world
            assert digest(WORK / str(world) / f"screen-{name}.npz") == rec["scores_sha256"]
            grids[p.name] = digest(p)
            for key, w in rec["selection"].items():
                rows.append(
                    {
                        "world": world,
                        "pool": name,
                        "rule": key,
                        "scale": rec["scale"],
                        "a": w["degree"][0],
                        "c": w["degree"][1],
                        "beta": w["full"][2],
                        "direct_beta": w["direct"],
                        "full_a": w["full"][0],
                        "full_c": w["full"][1],
                        "plateau": rec["plateau"],
                        "tail_plateau": rec["tail_plateau"],
                    }
                )
    assert len({r["graph_sha256"] for r in fit_records}) == SIZE
    write_rows(
        RESULT / "training.csv",
        [{k: v for k, v in r.items() if k != "source"} for r in fit_records],
    )
    write_rows(RESULT / "winners.csv", rows)
    save_json(
        RESULT / "screen-lock.json",
        {
            "sizes": [SIZE, 1024, 1418],
            "screens": grids,
            "training": digest(RESULT / "training.csv"),
            "source": screen_sources(),
            "reference_fits": digest(OUT / "market-reference-fits.csv"),
            "training_length": checked_length("training"),
            "evaluation_length": checked_length("evaluation"),
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("fit", "screen", "lock"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--range", nargs=2, type=int, metavar=("FIRST", "LAST"))
    args = parser.parse_args()
    if args.operation == "lock":
        lock()
        return
    start, end = args.range or (int(args.operation == "fit"), SIZE)
    assert int(args.operation == "fit") <= start <= end <= SIZE
    kernel()
    library()
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn")) as pool:
        jobs = {
            pool.submit(fit if args.operation == "fit" else screen_one, w): w
            for w in range(start, end + 1)
        }
        for i, future in enumerate(as_completed(jobs), 1):
            future.result()
            print(f"{args.operation} world {jobs[future]}, completed {i}/{len(jobs)}", flush=True)


if __name__ == "__main__":
    main()
