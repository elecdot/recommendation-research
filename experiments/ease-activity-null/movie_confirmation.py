"""Select once on the new movie screen, then apply the frozen rule to the final users."""

import argparse
import json
from itertools import combinations
from pathlib import Path
from statistics import median

import numpy as np
from chain_stability import table_distance
from check_ranks import paired_difference
from curveball import checkpoints
from margins import digest_matrix, realize
from movie_profiles import MOVIE_DATA, MOVIE_OUT, digest
from nulls import fit_bank, fit_null
from pure_null import CUTOFFS, assess, source_digest
from ranking import FAMILIES, Fold, Scorer, best, select_rules
from scipy import sparse
from study import write_rows


def load_cohort(name, manifest):
    folder = MOVIE_DATA / name
    h, y = (
        sparse.load_npz(folder / filename).tocsr()
        for filename in ("history.npz", "targets.npz")
    )
    assert (
        digest_matrix(h) == manifest[name]["history_sha256"]
        and digest_matrix(y) == manifest[name]["target_sha256"]
    )
    assert h.multiply(y).nnz == 0 and min(y.getnnz(axis=1)) > 0
    empty = sparse.csr_matrix(h.shape, dtype=np.float32)
    return Fold(h, y, empty, empty, np.arange(h.shape[0]))


def references(train, screen, sc, length):
    table_dir = MOVIE_DATA / "references"
    table_dir.mkdir(exist_ok=True)
    tables, records = {}, []
    matrix_sha = digest_matrix(train)
    times = (length // 2, length)
    for i in range(6):
        init_seed, chain_seed = map(
            int, np.random.SeedSequence([3212105, i]).generate_state(2)
        )
        missing = [t for t in times if not (table_dir / f"chain-{i}-{t}.npz").exists()]
        if missing:
            origin = (
                realize(train.getnnz(axis=1), train.getnnz(axis=0), init_seed)
                if i < 4
                else train
            )
            for attempts, _, graph in checkpoints(origin, chain_seed, missing):
                t = attempts // train.shape[0]
                print(f"Movie reference {i}, fitting at {t}", flush=True)
                degrees, table, info = fit_null(graph)
                np.testing.assert_array_equal(degrees, sc.degree)
                meta = {
                    "chain": i,
                    "start": "margins" if i < 4 else "observed",
                    "initial_seed": init_seed,
                    "chain_seed": chain_seed,
                    "length": t,
                    "train_sha256": matrix_sha,
                    "graph_sha256": digest_matrix(graph),
                    **info,
                }
                path = table_dir / f"chain-{i}-{t}.npz"
                partial = path.with_suffix(".partial.npz")
                np.savez_compressed(partial, mean=table, metadata=json.dumps(meta))
                partial.replace(path)
        for t in times:
            with np.load(table_dir / f"chain-{i}-{t}.npz") as saved:
                meta = json.loads(str(saved["metadata"]))
                assert (
                    meta["train_sha256"] == matrix_sha
                    and meta["chain_seed"] == chain_seed
                )
                tables[i, t] = saved["mean"]
                records.append(meta)
    sample = np.sort(
        np.random.default_rng(3212106).choice(
            len(screen.sample), min(128, len(screen.sample)), False
        )
    )
    distance = table_distance(train, screen.h[sample], sc.positive)
    late = distance(*(np.mean([tables[i, t] for i in range(6)], axis=0) for t in times))
    main_ref = np.mean([tables[i, length] for i in range(4)], axis=0)
    start = distance(main_ref, np.mean([tables[i, length] for i in (4, 5)], axis=0))
    same = [
        distance(tables[i, length], tables[j, length])
        for i, j in combinations(range(6), 2)
        if (i < 4) == (j < 4)
    ]
    metrics = [
        {
            "metric": k,
            "pooled_change": late[k],
            "start_gap": start[k],
            "same_start_noise": median(d[k] for d in same),
        }
        for k in late
    ]
    accepted = all(
        max(r["pooled_change"], r["start_gap"]) <= 1.5 * r["same_start_noise"]
        for r in metrics
        if r["metric"] in ("score_rel_rms", "table_rel_rms")
    )
    write_rows(MOVIE_OUT / f"reference-fits-{length}.csv", records)
    write_rows(MOVIE_OUT / f"reference-check-{length}.csv", metrics)
    return main_ref, accepted


def select():
    manifest = json.loads((MOVIE_OUT / "split.json").read_text())
    train = sparse.load_npz(MOVIE_DATA / "train.npz").tocsr()
    assert digest_matrix(train) == manifest["train_sha256"]
    screen = load_cohort("screen", manifest)
    bank, fit = fit_bank(train)
    sc = Scorer(train, bank)
    bank_path = MOVIE_DATA / "empirical.npz"
    sparse.save_npz(bank_path, bank)
    del bank
    length = 128
    table, passed = references(train, screen, sc, length)
    if not passed:
        length = 256
        table, passed = references(train, screen, sc, length)
    ref_path = MOVIE_DATA / "pooled.npy"
    np.save(ref_path, table)
    scale = sc.scale(table)
    scored = select_rules(sc, screen, table, scale)
    winners = {name: best(scored, name) for name in FAMILIES}
    write_rows(
        MOVIE_OUT / "grid.csv",
        [
            {"a": a, "c": c, "b": b, "ndcg100": v}
            for (a, c, b), v in sorted(scored.items())
        ],
    )
    rows = [
        {"family": n, "a": r[0], "c": r[1], "b": r[2], "screen_ndcg100": scored[r]}
        for n, r in winners.items()
    ]
    write_rows(MOVIE_OUT / "choices.csv", rows)
    locked = {
        "scoring_source_sha256": source_digest(),
        "confirmation_source_sha256": digest(Path(__file__)),
        "cohort_source_sha256": digest(Path(__file__).with_name("movie_profiles.py")),
        "diagnostic_source_sha256": digest(
            Path(__file__).with_name("chain_stability.py")
        ),
        "train_sha256": manifest["train_sha256"],
        "split_sha256": digest(MOVIE_OUT / "split.json"),
        "bank_sha256": digest(bank_path),
        "table_sha256": digest(ref_path),
        "scale": scale,
        "grid_sha256": digest(MOVIE_OUT / "grid.csv"),
        "choices_sha256": digest(MOVIE_OUT / "choices.csv"),
        "choices": winners,
        "reference_length": length,
        "reference_check_passed": passed,
        "empirical_fit": fit,
    }
    (MOVIE_OUT / "frozen.json").write_text(json.dumps(locked, indent=2) + "\n")
    print("Movie screening choices frozen", rows, flush=True)


def check_full_sort(sc, fold, table, native_bg, beta, events):
    ids = np.sort(
        np.random.default_rng(3212107).choice(
            len(fold.sample), min(128, len(fold.sample)), False
        )
    )
    discount = 1 / np.log2(np.arange(max(CUTOFFS)) + 2)
    ideal = np.r_[0, np.cumsum(discount)]
    raw_table = np.asarray(table, np.float32)
    checked = np.empty((2, len(ids), len(CUTOFFS)))
    for i, u in enumerate(ids):
        hist = fold.h.indices[fold.h.indptr[u] : fold.h.indptr[u + 1]]
        true = fold.y.indices[fold.y.indptr[u] : fold.y.indptr[u + 1]]
        pop = sc.freq[hist]
        pop = pop[pop > 0]
        p = np.asarray(sc.positive[hist].sum(axis=0)).ravel()
        m = np.asarray(sc.negative[hist].sum(axis=0)).ravel()
        e = sc.mean[np.floor(np.log2(pop)).astype(int)].sum(axis=0)
        ref = np.zeros_like(p)
        ref[sc.warm] = raw_table[np.searchsorted(sc.degree, pop)].sum(axis=0)[sc.codes]
        background = p + native_bg[0] * e + native_bg[1] * ref
        for j, b in enumerate((0.0, beta)):
            score = background + b * (m - ref)
            score[hist] = -np.inf
            top = np.argsort(-score, kind="stable")[: max(CUTOFFS)]
            dcg = (np.isin(top, true) * discount).cumsum()
            checked[j, i] = [dcg[k - 1] / ideal[min(k, len(true))] for k in CUTOFFS]
    difference = checked - np.stack(events)[:, ids]
    np.testing.assert_allclose(difference.mean(1), 0, atol=2e-6, rtol=0)
    return {
        "users": len(ids),
        "max_abs_user_error": dict(
            zip(map(str, CUTOFFS), abs(difference).max(axis=(0, 1)))
        ),
    }


def final():
    frozen_path = MOVIE_OUT / "frozen.json"
    locked = json.loads(frozen_path.read_text())
    assert source_digest() == locked["scoring_source_sha256"]
    assert digest(Path(__file__)) == locked["confirmation_source_sha256"]
    assert (
        digest(Path(__file__).with_name("movie_profiles.py"))
        == locked["cohort_source_sha256"]
    )
    assert (
        digest(Path(__file__).with_name("chain_stability.py"))
        == locked["diagnostic_source_sha256"]
    )
    assert digest(MOVIE_OUT / "split.json") == locked["split_sha256"]
    assert digest(MOVIE_OUT / "grid.csv") == locked["grid_sha256"]
    assert digest(MOVIE_OUT / "choices.csv") == locked["choices_sha256"]
    assert (
        digest(MOVIE_DATA / "empirical.npz") == locked["bank_sha256"]
        and digest(MOVIE_DATA / "pooled.npy") == locked["table_sha256"]
    )
    train = sparse.load_npz(MOVIE_DATA / "train.npz").tocsr()
    assert digest_matrix(train) == locked["train_sha256"]
    bank = sparse.load_npz(MOVIE_DATA / "empirical.npz").tocsr()
    sc = Scorer(train, bank)
    table = np.load(MOVIE_DATA / "pooled.npy")
    scale = locked["scale"]
    np.testing.assert_allclose(scale, sc.scale(table), rtol=1e-12)
    cohort = load_cohort("final", json.loads((MOVIE_OUT / "split.json").read_text()))
    degree = locked["choices"]["degree_null"]
    full = locked["choices"]["plus_observed_residual"]
    effects = assess(sc, cohort, table, scale, degree, full)
    bg = (degree[0], degree[1] * scale)
    full_sort = check_full_sort(
        sc, cohort, table, bg, full[2], effects["native_selected"]
    )
    b = locked["choices"]["nonzero_challenger"][2]
    challenger = sc.evaluate(
        cohort, table, 1.0, [(*bg, 0), (*bg, b)], CUTOFFS, degree_centered=True
    )
    effects["native_nonzero_challenger"] = (challenger[:, 0], challenger[:, 1])
    nominee = locked["choices"]["nonzero_challenger"]
    nominated = sc.evaluate(cohort, table, scale, [nominee], CUTOFFS)
    effects["selected_nonzero_minus_degree"] = (
        effects["selected_full_minus_degree"][0],
        nominated[:, 0],
    )
    rows = []
    for name, (off, on) in effects.items():
        for j, k in enumerate(CUTOFFS):
            rows.append(
                {
                    "contrast": name,
                    "k": k,
                    "users": len(cohort.sample),
                    "off": off[:, j].mean(),
                    "on": on[:, j].mean(),
                    **paired_difference(on[:, j], off[:, j]),
                }
            )
    np.savez_compressed(
        MOVIE_DATA / "final-events.npz", **{k: np.stack(v) for k, v in effects.items()}
    )
    write_rows(MOVIE_OUT / "final.csv", rows)
    details = {
        "independent_full_sort": full_sort,
        "frozen_sha256": digest(frozen_path),
        "cold_targets": int(cohort.y[:, sc.freq == 0].nnz),
        "targets": cohort.y.nnz,
        "cold_history": int(cohort.h[:, sc.freq == 0].nnz),
        "histories": cohort.h.nnz,
        "events_sha256": digest(MOVIE_DATA / "final-events.npz"),
    }
    (MOVIE_OUT / "assessment.json").write_text(json.dumps(details, indent=2) + "\n")
    print([r for r in rows if r["contrast"] == "native_selected" and r["k"] == 100])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("select", "final"))
    if parser.parse_args().stage == "select":
        select()
    else:
        final()
