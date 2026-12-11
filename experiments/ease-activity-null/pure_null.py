"""Run independent, full-size EASE fits and coefficient searches in fixed-margin worlds."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from hashlib import file_digest, sha256
from multiprocessing import get_context

import numpy as np
from check_ranks import paired_difference
from evaluation_null import cohort_margins, make_fold, synthetic_graph
from margins import digest_matrix
from nulls import CACHE, DATA, HERE, OUT, ROOT, fit_bank, fit_null
from ranking import FAMILIES, Scorer, best, select_rules, validation_cohorts
from scipy import sparse
from scoring import library
from study import write_rows

MASTER = 20261211
CUTOFFS = (20, 100, 500)
RESULTS = OUT / "pure-null"
INPUTS = {
    "fit-full.npz": "e68e651a7a1fca15d9907fc8cd787a4940fb2aac6b27866eba8616b950e205da",
    "val-history.npz": "42b594a6294769963ada2658f80886e9912a765e1e41942809e97a2d6f44bd03",
    "val-target.npz": "268b79bb5f4575de93496dc2b1f1ca034180e706c2666053e6151c20e2ffb0b2",
}


def seeds(world, component, count):
    sequence = np.random.SeedSequence([MASTER, world, component])
    return [int(seed) for seed in sequence.generate_state(count)]


def source_digest():
    files = [
        HERE / f
        for f in (
            "pure_null.py",
            "evaluation_null.py",
            "margins.py",
            "curveball.py",
            "nulls.py",
            "ranking.py",
            "check_ranks.py",
        )
    ]
    historical = ROOT / "agents/ease-negative-weight-ranking"
    files += [
        historical / f for f in ("fit.py", "scoring.py", "metrics.cpp", "study.py")
    ]
    h = sha256()
    for path in files:
        h.update(path.name.encode() + b"\0" + path.read_bytes())
    return h.hexdigest()


def popularity_ndcg(freq, fold):
    order = np.argsort(-freq, kind="stable")
    discount = 1 / np.log2(np.arange(max(CUTOFFS)) + 2)
    ideal = np.r_[0, discount.cumsum()]
    events = []
    for user in range(fold.h.shape[0]):
        known = fold.h.indices[fold.h.indptr[user] : fold.h.indptr[user + 1]]
        targets = fold.y.indices[fold.y.indptr[user] : fold.y.indptr[user + 1]]
        top = order[~np.isin(order, known)][: max(CUTOFFS)]
        dcg = np.cumsum(np.isin(top, targets) * discount)
        events.append([dcg[k - 1] / ideal[min(len(targets), k)] for k in CUTOFFS])
    return np.asarray(events)


def assess(sc, fold, table, scale, degree, full):
    assert degree[2] == 0
    historical_scale = json.loads((OUT / "run.json").read_text())["degree_scale"]
    native_bg = (degree[0], degree[1] * scale)
    native_rules = [
        (*native_bg, 0),
        (*native_bg, full[2]),
        (*native_bg, 1.75),
        (-2, historical_scale, 0),
        (-2, historical_scale, 1.75),
    ]
    native = sc.evaluate(fold, table, 1.0, native_rules, CUTOFFS, degree_centered=True)
    scaled = sc.evaluate(
        fold,
        table,
        scale,
        [degree, (*degree[:2], full[2])],
        CUTOFFS,
        degree_centered=True,
    )
    legacy = sc.evaluate(fold, table, scale, [degree, full], CUTOFFS)
    np.testing.assert_allclose(
        native[:, 0].mean(0), legacy[:, 0].mean(0), rtol=0, atol=2e-6
    )
    np.testing.assert_array_equal(scaled[:, 0], legacy[:, 0])
    return {
        "native_selected": (native[:, 0], native[:, 1]),
        "scaled_selected": (scaled[:, 0], scaled[:, 1]),
        "selected_full_minus_degree": (legacy[:, 0], legacy[:, 1]),
        "native_fixed_beta": (native[:, 0], native[:, 2]),
        "native_frozen_yelp_rule": (native[:, 3], native[:, 4]),
        "popularity_minus_degree": (legacy[:, 0], popularity_ndcg(sc.freq, fold)),
    }


def score_world(sc, screen, check, table):
    scale = sc.scale(table)
    assert np.isfinite(scale) and scale > 0
    scored = select_rules(sc, screen, table, scale)
    winners = {family: best(scored, family) for family in FAMILIES}
    choices = [
        {"family": family, "a": a, "c": c, "b": b, "screen_ndcg100": scored[a, c, b]}
        for family, (a, c, b) in winners.items()
    ]
    grid = [
        {"a": a, "c": c, "b": b, "ndcg100": value}
        for (a, c, b), value in sorted(scored.items())
    ]
    contrasts = assess(
        sc,
        check,
        table,
        scale,
        winners["degree_null"],
        winners["plus_observed_residual"],
    )
    effects = []
    for name, (off, on) in contrasts.items():
        for j, k in enumerate(CUTOFFS):
            effects.append(
                dict(
                    contrast=name,
                    k=k,
                    users=len(check.sample),
                    off=off[:, j].mean(),
                    on=on[:, j].mean(),
                    **paired_difference(on[:, j], off[:, j]),
                )
            )
    return {
        "scale": scale,
        "choices": choices,
        "grid": grid,
        "effects": effects,
    }, contrasts


def run_world(world, length, root, train_margins, cohorts, fingerprint):
    directory = root / f"world-{world:03d}"
    directory.mkdir(parents=True, exist_ok=True)
    dest = directory / "result.json"
    if dest.exists():
        saved = json.loads(dest.read_text())
        if (
            saved["code_sha256"] != fingerprint
            or not (directory / "events.npz").is_file()
        ):
            raise ValueError(f"Run inputs or event archive differ in {directory}")
        return saved
    records, refs = [], []
    with ThreadPoolExecutor(max_workers=1) as generator:
        drawings = [
            generator.submit(
                synthetic_graph, *train_margins, *seeds(world, i, 2), length
            )
            for i in range(5)
        ]
        evaluation = [
            generator.submit(make_fold, cohort, seeds(world, 5 + i, 3), length)
            for i, cohort in enumerate(cohorts)
        ]
        for i, drawing in enumerate(drawings):
            graph = drawing.result()
            start_seed, chain_seed = seeds(world, i, 2)
            print(
                f"World {world} fitting {'empirical' if i == 0 else 'reference ' + str(i)}",
                flush=True,
            )
            if i == 0:
                bank, fit = fit_bank(graph)
                sc = Scorer(graph, bank)
                del bank
            else:
                degrees, mean, fit = fit_null(graph)
                np.testing.assert_array_equal(degrees, sc.degree)
                refs.append(mean)
            records.append(
                {
                    "fit": i,
                    "start_seed": start_seed,
                    "chain_seed": chain_seed,
                    "graph_sha256": digest_matrix(graph),
                    "cutoff": fit["cutoff"],
                    "retained": fit["retained"],
                    "negative": fit["negative"],
                }
            )
        (screen, screen_meta), (check, check_meta) = [f.result() for f in evaluation]
    assert len({r["graph_sha256"] for r in records}) == 5
    print(
        f"World {world} selecting on {len(screen.sample)} synthetic users", flush=True
    )
    result, contrasts = score_world(sc, screen, check, np.mean(refs, axis=0))
    result.update(
        world=world,
        length=length,
        master_seed=MASTER,
        code_sha256=fingerprint,
        fits=records,
        cohorts=[
            dict(cohort="screen", **screen_meta),
            dict(cohort="assessment", **check_meta),
        ],
    )
    np.savez_compressed(
        directory / "events.npz", **{n: np.stack(v) for n, v in contrasts.items()}
    )
    partial = dest.with_suffix(".partial.json")
    partial.write_text(json.dumps(result, indent=1) + "\n")
    partial.replace(dest)
    return result


def export(root):
    worlds = [
        json.loads(p.read_text()) for p in sorted(root.glob("world-*/result.json"))
    ]
    for name in ("fits", "cohorts", "choices", "effects", "grid"):
        write_rows(
            RESULTS / f"{name}.csv",
            [dict(world=w["world"], **row) for w in worlds for row in w[name]],
        )
    write_rows(
        RESULTS / "runs.csv",
        [
            {
                k: w[k]
                for k in ("world", "length", "scale", "master_seed", "code_sha256")
            }
            for w in worlds
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--worlds", nargs=2, type=int, default=(1, 24), metavar=("FIRST", "LAST")
    )
    args = parser.parse_args()
    for name, expected in INPUTS.items():
        with (DATA / name).open("rb") as stream:
            assert file_digest(stream, "sha256").hexdigest() == expected
    original = sparse.load_npz(DATA / "fit-full.npz").tocsr()
    margins = (original.getnnz(axis=1), original.getnnz(axis=0))
    cohorts = [cohort_margins(fold) for fold in validation_cohorts()]
    del original
    fingerprint = source_digest()
    root = CACHE / f"pure-null-{args.length}"
    library()
    with ProcessPoolExecutor(
        max_workers=args.workers, mp_context=get_context("spawn")
    ) as workers:
        futures = [
            workers.submit(
                run_world, world, args.length, root, margins, cohorts, fingerprint
            )
            for world in range(args.worlds[0], args.worlds[1] + 1)
        ]
        for future in as_completed(futures):
            record = future.result()
            export(root)
            effect = next(
                r
                for r in record["effects"]
                if r["contrast"] == "native_selected" and r["k"] == 100
            )
            print(
                f"Completed world {record['world']}, primary delta {effect['diff']:.7f}",
                flush=True,
            )


if __name__ == "__main__":
    main()
