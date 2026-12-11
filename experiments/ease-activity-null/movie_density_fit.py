"""Fit the conditional, preregistered MovieLens negative-support study using screen data only."""

import csv
import json
from itertools import combinations
from statistics import median

import numpy as np
from chain_stability import table_distance
from curveball import checkpoints
from margins import digest_matrix, realize
from movie_confirmation import load_cohort
from movie_density import (
    ARCHIVE,
    AUDIT,
    FINITE,
    GATE,
    HERE,
    LEVELS,
    LIMIT,
    MOVIE_OUT,
    PROTOCOL,
    RESERVE_SEED,
    RESULTS,
    committed,
    degree_tables,
    digest,
    empirical_levels,
    read_json,
    read_training,
    stage_one_gate,
    value_hash,
    write_json,
)
from movie_density_candidates import build, tail_coordinates
from movie_density_rank import (
    CompactScores,
    direct_native,
    plateau,
    radius_path,
    rules,
    winners,
)
from movie_profiles import MOVIE_DATA
from nulls import RIDGE, fitted_blocks
from pure_null import source_digest
from ranking import Scorer
from study import write_rows


def fingerprints():
    own = (
        "movie_density.py",
        "movie_density_fit.py",
        "movie_density_rank.py",
        "movie_density_candidates.py",
        "movie_density_reserve.py",
        "movie_density_check.py",
        "movie_profiles.py",
        "movie_confirmation.py",
        "chain_stability.py",
    )
    return {
        **{f: committed(HERE / f) for f in own},
        "protocol": committed(PROTOCOL),
        "legacy_scorer": source_digest(),
        "finite_grid": committed(FINITE),
        "limit_grid": committed(LIMIT),
        "candidate_generator": committed(AUDIT / "candidates.py"),
        "extra_grid": committed(RESULTS / "additional-candidates.csv"),
        "conditional_tail_grid": committed(RESULTS / "tail-candidates.csv"),
        "coordinate_audit": committed(RESULTS / "candidate-registration.json"),
        "stage_one_gate": committed(GATE),
        "historical_movie_lock": committed(MOVIE_OUT / "frozen.json"),
        "split": committed(MOVIE_OUT / "split.json"),
        "reserve_registration": committed(MOVIE_OUT / "unscored-cohort.json"),
        "checkpoint_hashes": committed(MOVIE_OUT / "reference-fits-128.csv"),
    }


def generate_references(train, code):
    with (MOVIE_OUT / "reference-fits-128.csv").open() as f:
        raw = list(csv.DictReader(f))
    expected = {(int(r["chain"]), int(r["length"])): r for r in raw}
    warm = np.flatnonzero(train.getnnz(axis=0))
    _, classes = np.unique(train.getnnz(axis=0)[warm], return_inverse=True)
    tables, fits = {}, []
    folder = ARCHIVE / "references"
    folder.mkdir(parents=True, exist_ok=True)
    for chain in range(6):
        paths = {t: folder / f"chain-{chain}-{t}.npz" for t in (64, 128)}
        missing = [t for t, p in paths.items() if not p.exists()]
        if missing:
            meta = expected[chain, 128]
            initial_seed, chain_seed = map(
                int, np.random.SeedSequence([3212105, chain]).generate_state(2)
            )
            assert initial_seed == int(meta["initial_seed"]) and chain_seed == int(
                meta["chain_seed"]
            )
            origin = (
                realize(train.getnnz(axis=1), train.getnnz(axis=0), initial_seed)
                if chain < 4
                else train
            )
            for t, _, graph in checkpoints(origin, chain_seed, missing):
                length = t // train.shape[0]
                sha = digest_matrix(graph)
                assert sha == expected[chain, length]["graph_sha256"]
                print(f"Movie density: fit chain {chain} at {length}", flush=True)
                tab, rec = degree_tables(
                    fitted_blocks(graph[:, warm].tocsr(), RIDGE), classes
                )
                data = {
                    "graph_sha256": sha,
                    "core_sha256": code,
                    "ridge": RIDGE,
                    "fits": rec,
                }
                path = paths[length]
                part = path.with_suffix(".partial.npz")
                np.savez_compressed(part, metadata=json.dumps(data), **tab)
                part.replace(path)
        for length, path in paths.items():
            orig = expected[chain, length]
            with np.load(path) as f:
                meta = json.loads(str(f["metadata"]))
                assert (
                    meta["graph_sha256"] == orig["graph_sha256"]
                    and meta["core_sha256"] == code
                )
                assert meta["ridge"] == RIDGE and set(meta["fits"]) == set(LEVELS)
                for level in LEVELS:
                    tables[chain, length, level] = f[level]
                    fits.append(
                        {
                            "level": level,
                            "chain": chain,
                            "start": orig["start"],
                            "length": length,
                            "initial_seed": orig["initial_seed"],
                            "chain_seed": orig["chain_seed"],
                            "graph_sha256": meta["graph_sha256"],
                            **meta["fits"][level],
                        }
                    )
    write_rows(RESULTS / "reference-fits.csv", fits)
    return tables


def check_references(train, screen, positive, tabs):
    rng = np.random.default_rng(3212106)
    users = np.sort(
        rng.choice(len(screen.sample), min(128, len(screen.sample)), replace=False)
    )
    distance = table_distance(train, screen.h[users], positive)
    summary, passed, pooled = [], {}, {}
    for level in LEVELS:

        def avg(chains, length, selected_level=level):
            return np.mean([tabs[i, length, selected_level] for i in chains], axis=0)

        main = avg(range(4), 128)
        late = distance(avg(range(6), 64), avg(range(6), 128))
        start = distance(main, avg((4, 5), 128))
        four = distance(avg(range(4), 64), main)
        blocks = distance(avg((0, 1), 128), avg((2, 3), 128))
        within = [distance(tabs[i, 64, level], tabs[i, 128, level]) for i in range(4)]
        same = [
            distance(tabs[i, 128, level], tabs[j, 128, level])
            for i, j in combinations(range(6), 2)
            if (i < 4) == (j < 4)
        ]
        rows = [
            {
                "level": level,
                "metric": key,
                "pooled_change": late[key],
                "margin_four_change": four[key],
                "start_gap": start[key],
                "margin_two_plus_two_gap": blocks[key],
                "median_margin_single_chain_change": median(d[key] for d in within),
                "same_start_noise": median(d[key] for d in same),
            }
            for key in late
        ]
        passed[level] = all(
            max(r["pooled_change"], r["start_gap"]) <= 1.5 * r["same_start_noise"]
            for r in rows
            if r["metric"] in ("score_rel_rms", "table_rel_rms")
        )
        summary.extend(rows)
        pooled[level] = main
    write_rows(RESULTS / "reference-precision.csv", summary)
    return pooled, passed


def high_against_old(train, screen, sc, bank, native, scale):
    """The high empirical fit is unchanged; measure the changed reference on the screen."""
    original = read_json(MOVIE_OUT / "frozen.json")
    orig_path = MOVIE_DATA / "pooled.npy"
    assert digest(orig_path) == original["table_sha256"]
    old = np.load(orig_path)
    with (MOVIE_OUT / "reference-fits-128.csv").open() as f:
        historical = {
            int(r["chain"]): int(r["negative"])
            for r in csv.DictReader(f)
            if r["start"] == "margins" and int(r["length"]) == 128
        }
    with (RESULTS / "reference-fits.csv").open() as f:
        current = {
            int(r["chain"]): int(r["retained_negative"])
            for r in csv.DictReader(f)
            if r["level"] == "movie"
            and r["start"] == "margins"
            and int(r["length"]) == 128
        }
    assert set(historical) == set(current) == set(range(4))
    previous = bank.copy()
    previous.data = np.maximum(-previous.data, 0)
    previous.eliminate_zeros()
    assert value_hash(previous) == value_hash(sc.negative)
    np.testing.assert_allclose(sc.scale(old), original["scale"], rtol=1e-12, atol=0)
    ids = np.sort(
        np.random.default_rng(3212106).choice(len(screen.sample), 128, replace=False)
    )
    dist = table_distance(train, screen.h[ids], sc.positive)
    write_json(
        RESULTS / "old-high-reference.json",
        {
            "screen_projection_users": len(ids),
            "screen_selection_seed": 3212106,
            "old_mixed_sign_reference_counts": historical,
            "matched_negative_reference_counts": current,
            "unchanged_empirical_negative_value_sha256": value_hash(previous),
            "old_scale": original["scale"],
            "new_scale": scale,
            "old_reference_sha256": digest(orig_path),
            "relative_distances_native": dist(old, native),
            "relative_distances_training_scaled": dist(
                old * original["scale"], native * scale
            ),
        },
    )


def fit():
    stage_one_gate()
    code = fingerprints()
    train, bank = read_training()
    manifest = read_json(MOVIE_OUT / "split.json")
    screen = load_cohort("screen", manifest)
    directory = ARCHIVE / "tables"
    directory.mkdir(parents=True, exist_ok=True)
    tabs = generate_references(
        train,
        {
            k: code[k]
            for k in ("legacy_scorer", "movie_density.py", "movie_density_fit.py")
        },
    )
    positive = bank.maximum(0)
    positive.eliminate_zeros()
    pos_sha = value_hash(positive)
    pooled, passed = check_references(train, screen, positive, tabs)
    coords, common, _ = build()
    assert set(coords) - common == set(rules(RESULTS / "additional-candidates.csv"))
    common_ids = [i for i, rule in enumerate(coords) if rule in common]
    limits = rules(LIMIT)
    assert len(coords) == len(set(coords)) and len(limits) == len(set(limits))
    last_count = 0
    info, budget_rows, fit_rows, direct_rows = {}, [], [], []
    radius_rows, primary_scores = [], {}
    for level, selected, row in empirical_levels(
        bank, len(np.flatnonzero(train.getnnz(axis=0)))
    ):
        print(f"Movie density: screening level {level}", flush=True)
        sc = Scorer(train, selected)
        assert value_hash(sc.positive) == pos_sha
        if level == "movie":
            assert value_hash(selected) == value_hash(bank)
        table = pooled[level]
        table_path = directory / f"{level}.npy"
        np.save(table_path, table)
        scale = sc.scale(table)
        assert np.isfinite(scale) and scale > 0
        if level == "movie":
            high_against_old(train, screen, sc, bank, table, scale)
        screen_scores = CompactScores(sc, screen, table, scale, 100)
        scores = screen_scores.finite(coords)
        primary_scores[level] = scores
        path = radius_path(coords, scores, (5, 8, 16, 32, 64, 128))
        radius_rows.extend({"level": level, **r} for r in path)
        nominated = winners(coords, scores)
        direct, direct_grid = direct_native(
            sc, screen, table, scale, coords, nominated["degree_null"]
        )
        direct_rows.extend({"level": level, **r} for r in direct_grid)
        limit_scores, ties = screen_scores.limits(limits)
        zero_modes = {}
        rows = []
        for mode, grid, values, boundary in (
            ("p1", coords, scores, None),
            ("p0", limits, limit_scores[0], ties[0]),
            ("finite_ray_limit", limits, limit_scores[1], ties[1]),
        ):
            current = winners(grid, values)
            if mode != "p1":
                zero_modes[mode] = current
            for (a, c, b), v in zip(grid, values, strict=True):
                rows.append({"mode": mode, "a": a, "c": c, "b": b, "screen_ndcg100": v})
            for family, rule in current.items():
                j = grid.index(rule)
                fit_rows.append(
                    {
                        "level": level,
                        "mode": mode,
                        "family": family,
                        "a": rule[0],
                        "c": rule[1],
                        "b": rule[2],
                        "screen_ndcg100": values[j],
                        "minus_finite_family": values[j]
                        - scores[coords.index(nominated[family])],
                        "mean_boundary_tie_size": ""
                        if boundary is None
                        else boundary[j],
                    }
                )
        common_rules = [coords[j] for j in common_ids]
        common_selected = winners(common_rules, scores[common_ids])
        for family, rule in common_selected.items():
            j = coords.index(rule)
            fit_rows.append(
                {
                    "level": level,
                    "mode": "stage_one_grid_only",
                    "family": family,
                    "a": rule[0],
                    "c": rule[1],
                    "b": rule[2],
                    "screen_ndcg100": scores[j],
                    "minus_finite_family": scores[j]
                    - scores[coords.index(nominated[family])],
                    "mean_boundary_tie_size": "",
                }
            )
        gridfile = RESULTS / f"grid-{level}.csv"
        write_rows(gridfile, rows)
        budget_rows.append(
            {
                "level": level,
                **row,
                "new_negatives_since_previous": row["retained_negative"] - last_count,
                **screen_scores.screen_rms(nominated["plus_observed_residual"][2]),
            }
        )
        last_count = row["retained_negative"]
        info[level] = {
            "scale": scale,
            "choices": nominated,
            "direct_native": direct,
            "limits": zero_modes,
            "cap128_plateau": plateau(path, (32, 64, 128)),
            "table_sha256": digest(table_path),
            "bank_value_sha256": value_hash(selected),
            "grid_sha256": digest(gridfile),
        }
    trigger = any(
        not all(info[q]["cap128_plateau"].values()) for q in ("yelp", "movie")
    )
    if trigger:
        extra = tail_coordinates()
        assert extra == rules(RESULTS / "tail-candidates.csv") and not set(
            extra
        ).intersection(coords)
        enlarged = coords + extra
        for level, selected, _ in empirical_levels(
            bank, np.count_nonzero(train.getnnz(axis=0))
        ):
            print("Movie density: matched screening tails for", level, flush=True)
            sc = Scorer(train, selected)
            score = CompactScores(
                sc, screen, pooled[level], info[level]["scale"], 100
            ).finite(extra)
            combined = np.r_[primary_scores[level], score]
            path = radius_path(enlarged, combined, (128, 256, 512))
            radius_rows.extend({"level": level, **r} for r in path if r["cap"] != 128)
            info[level]["cap512_plateau"] = plateau(path, (128, 256, 512))
            tail_file = RESULTS / f"tail-scores-{level}.csv"
            write_rows(
                tail_file,
                [
                    {"a": a, "c": c, "b": b, "screen_ndcg100": v}
                    for (a, c, b), v in zip(extra, score, strict=True)
                ],
            )
            info[level]["tail_grid_sha256"] = digest(tail_file)
            info[level]["tail_choices"] = {
                str(cap): {
                    r["family"]: (r["a"], r["c"], r["b"])
                    for r in path
                    if r["cap"] == cap
                }
                for cap in (256, 512)
            }
    search_resolved = not trigger or all(
        all(info[q]["cap512_plateau"].values()) for q in ("yelp", "movie")
    )
    write_rows(RESULTS / "search-radius.csv", radius_rows)
    write_rows(RESULTS / "empirical-budgets.csv", budget_rows)
    write_rows(RESULTS / "choices.csv", fit_rows)
    write_rows(RESULTS / "direct-native-screen.csv", direct_rows)
    locked = {
        "inputs": code,
        "levels": info,
        "positive_value_sha256": pos_sha,
        "reserve_mask_seed": RESERVE_SEED,
        "reference_checks": passed,
        "reference_gate_pass": passed["movie"] and passed["yelp"],
        "all_density_tail_triggered": trigger,
        "endpoint_search_gate_pass": search_resolved,
        "outputs": {
            f: digest(RESULTS / f)
            for f in (
                "empirical-budgets.csv",
                "choices.csv",
                "direct-native-screen.csv",
                "search-radius.csv",
                "reference-fits.csv",
                "reference-precision.csv",
                "old-high-reference.json",
            )
        },
    }
    write_json(RESULTS / "frozen.json", locked)
    print(
        "Screening completed; endpoint gates (reference, finite range):",
        locked["reference_gate_pass"],
        locked["endpoint_search_gate_pass"],
        flush=True,
    )


if __name__ == "__main__":
    fit()
