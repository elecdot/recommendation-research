"""Audit independent fit/selection/evaluation records and quantify world-level recurrence."""

import argparse
import csv
import json
from itertools import product
from statistics import median

import numpy as np
from check_ranks import paired_difference
from nulls import CACHE, OUT
from pure_null import CUTOFFS, MASTER, RESULTS, seeds
from ranking import FAMILIES, best, validation_cohorts
from scipy.stats import beta, t
from study import write_rows


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def stability(length, eight=False):
    suffix = "-eight" if eight else ""
    data = read_csv(OUT / f"chain-length-distances{suffix}.csv")
    pooled = next(
        r
        for r in data
        if r["comparison"] == "pooled_length" and int(r["right"]) == length
    )
    start = next(
        r
        for r in data
        if r["comparison"] == "between_starts" and r["right"] == f"margins-{length}"
    )
    pairs = [
        r
        for r in data
        if r["comparison"] == "between_chain" and r["right"].endswith(f"-{length}")
    ]
    fits = {
        f"{r['seed']}-{r['length']}": r["start"]
        for r in read_csv(OUT / f"chain-length-fits{suffix}.csv")
    }
    same = [r for r in pairs if fits[r["left"]] == fits[r["right"]]]
    assert (len(pairs), len(same)) == ((28, 12) if eight else (6, 2))
    records = []
    for metric in (
        "table_rel_rms",
        "score_rel_rms",
        "top100_score_rel_rms",
        "rare_table_rel_rms",
        "common_table_rel_rms",
    ):
        noise = median(float(r[metric]) for r in same)
        records.append(
            {
                "metric": metric,
                "late_change": float(pooled[metric]),
                "start_gap": float(start[metric]),
                "same_start_noise": noise,
                "all_pair_noise": median(float(r[metric]) for r in pairs),
                "within_noise": max(float(pooled[metric]), float(start[metric]))
                <= 1.5 * noise,
            }
        )
    accepted = (
        all(r["within_noise"] for r in records[:2]) and records[1]["late_change"] < 0.05
    )
    write_rows(OUT / f"chain-length-decision-{length}{suffix}.csv", records)
    return accepted, records


def audit(world, directory):
    record = json.loads((directory / "result.json").read_text())
    assert record["world"] == world and record["master_seed"] == MASTER
    assert [r["fit"] for r in record["fits"]] == list(range(5))
    for r in record["fits"]:
        assert [r["start_seed"], r["chain_seed"]] == seeds(world, r["fit"], 2)
        assert 0 < r["negative"] < r["retained"] and r["cutoff"] > 0
    for i, r in enumerate(record["cohorts"]):
        assert [r["initial_seed"], r["chain_seed"], r["mask_seed"]] == seeds(
            world, 5 + i, 3
        )
    scored = {(r["a"], r["c"], r["b"]): r["ndcg100"] for r in record["grid"]}
    grid = (-4, -2, -1, 0, 1, 2, 4)
    coarse = {r: scored[r] for r in product(grid, grid, sorted((*grid, 1.75)))}
    for family, admissible in FAMILIES.items():
        winner = best(coarse, family)
        axes = [
            tuple(v + step * max(1, abs(v)) for step in (-0.25, 0, 0.25))
            for v in winner
        ]
        assert all(rule in scored for rule in product(*axes) if admissible(rule))
    winners = {r["family"]: (r["a"], r["c"], r["b"]) for r in record["choices"]}
    replay_order = coarse | {r: scored[r] for r in sorted(set(scored) - set(coarse))}
    assert winners == {name: best(replay_order, name) for name in FAMILIES}
    with np.load(directory / "events.npz") as events:
        assert len(record["effects"]) == len(events.files) * len(CUTOFFS) == 18
        for r in record["effects"]:
            off, on = events[r["contrast"]][:, :, CUTOFFS.index(r["k"])]
            assert len(off) == len(on) == r["users"] == 1418
            actual = {"off": off.mean(), "on": on.mean(), **paired_difference(on, off)}
            np.testing.assert_allclose(
                [r[k] for k in actual], list(actual.values()), atol=1e-12, rtol=0
            )
    return record


def rate_interval(hits, n, tail):
    lo = beta.ppf(tail, hits, n - hits + 1) if hits else 0.0
    hi = beta.ppf(1 - tail, hits + 1, n - hits) if hits < n else 1.0
    return lo, hi


def summarize(length, first, last):
    root = CACHE / f"pure-null-{length}"
    worlds = [audit(i, root / f"world-{i:03d}") for i in range(first, last + 1)]
    assert len(worlds) >= 24 and len({w["code_sha256"] for w in worlds}) == 1
    assert all(w["length"] == length for w in worlds)
    assert len({r["graph_sha256"] for w in worlds for r in w["fits"]}) == 5 * len(
        worlds
    )
    assert len({r["union_sha256"] for w in worlds for r in w["cohorts"]}) == 2 * len(
        worlds
    )
    sizes = [(f.h.nnz, f.y.nnz) for f in validation_cohorts()]
    assert all(
        [(r["history_edges"], r["target_edges"]) for r in w["cohorts"]] == sizes
        for w in worlds
    )
    center = read_csv(OUT / "degree-centered-fixed.csv")
    native_row = next(
        r
        for r in center
        if (r["reference"], r["background_anchor"], r["k"])
        == ("native_magnitude", "degree_null", "100")
    )
    native = float(native_row["diff"])
    yelp_relative = native / float(native_row["ndcg_off"])
    rows = []
    for name in (r["contrast"] for r in worlds[0]["effects"] if r["k"] == 100):
        effects = [
            next(r for r in w["effects"] if r["contrast"] == name and r["k"] == 100)
            for w in worlds
        ]
        values = np.array([r["diff"] for r in effects])
        relative = values / np.array([r["off"] for r in effects])
        width = (
            t.ppf(0.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
        )
        rows.append(
            {
                "contrast": name,
                "worlds": len(values),
                "mean": values.mean(),
                "mean_lo": values.mean() - width,
                "mean_hi": values.mean() + width,
                "median": np.median(values),
                "minimum": values.min(),
                "maximum": values.max(),
                "mean_off": np.mean([r["off"] for r in effects]),
                "mean_on": np.mean([r["on"] for r in effects]),
                "mean_relative": relative.mean(),
                "median_relative": np.median(relative),
                "at_least_yelp_relative": int((relative >= yelp_relative).sum()),
                "positive": int((values > 0).sum()),
                "zero": int((values == 0).sum()),
                "paired_lo_above_zero": sum(r["lo"] > 0 for r in effects),
                "paired_hi_below_zero": sum(r["hi"] < 0 for r in effects),
                "at_least_0_002": int((values >= 0.002).sum()),
                "at_least_0_0045": int((values >= 0.0045).sum()),
            }
        )
    primary = [
        next(
            r["diff"]
            for r in w["effects"]
            if r["contrast"] == "native_selected" and r["k"] == 100
        )
        for w in worlds
    ]
    hits = sum(v >= native for v in primary)
    n = len(primary)
    lo, hi = rate_interval(hits, n, 0.05)
    two_lo, two_hi = rate_interval(hits, n, 0.025)
    decision = (
        "rare_at_20pct"
        if hi < 0.2
        else ("frequent_at_20pct" if lo > 0.2 else "additional_batch")
    )
    checkpoint = {
        "worlds": n,
        "first": first,
        "last": last,
        "yelp_native": native,
        "yelp_relative": yelp_relative,
        "at_least_yelp": hits,
        "rate": hits / n,
        "exact95_low": two_lo,
        "exact95_high": two_hi,
        "one_sided95_low": lo,
        "one_sided95_high": hi,
        "branch": decision,
    }
    write_rows(RESULTS / f"summary-{first}-{last}.csv", rows)
    write_rows(RESULTS / f"recurrence-{first}-{last}.csv", [checkpoint])
    sensitivity = []
    for cohort in ("matched-yelp", "matched-yelp-second"):
        effect = next(
            float(r["diff"])
            for r in read_csv(OUT / cohort / "effects.csv")
            if r["contrast"] == "native_selected" and r["k"] == "100"
        )
        count = sum(v >= effect for v in primary)
        lower, upper = rate_interval(count, n, 0.025)
        sensitivity.append(
            {
                "yelp_replay": cohort,
                "gain": effect,
                "worlds": n,
                "at_least_gain": count,
                "rate": count / n,
                "exact95_low": lower,
                "exact95_high": upper,
            }
        )
    write_rows(RESULTS / f"reference-sensitivity-{first}-{last}.csv", sensitivity)
    cutoffs = []
    for k in CUTOFFS:
        yelp = next(
            r
            for r in center
            if (r["reference"], r["background_anchor"], r["k"])
            == ("native_magnitude", "degree_null", str(k))
        )
        null = [
            next(
                r["diff"]
                for r in w["effects"]
                if r["contrast"] == "native_selected" and r["k"] == k
            )
            for w in worlds
        ]
        cutoffs.append(
            {
                "k": k,
                "yelp_gain": yelp["diff"],
                "yelp_lo": yelp["lo"],
                "yelp_hi": yelp["hi"],
                "null_mean": np.mean(null),
                "null_median": np.median(null),
                "null_min": min(null),
                "null_max": max(null),
            }
        )
    write_rows(RESULTS / f"cutoffs-{first}-{last}.csv", cutoffs)
    choices = [{r["family"]: r for r in w["choices"]} for w in worlds]
    full = [r["plus_observed_residual"] for r in choices]
    degree = [r["degree_null"] for r in choices]
    write_rows(
        RESULTS / f"selection-summary-{first}-{last}.csv",
        [
            {
                "worlds": n,
                "positive_b": sum(r["b"] > 0 for r in full),
                "zero_b": sum(r["b"] == 0 for r in full),
                "negative_b": sum(r["b"] < 0 for r in full),
                "degree_both_backgrounds_at_plus_five": sum(
                    r["a"] == r["c"] == 5 for r in degree
                ),
                "mean_screen_full_minus_degree": np.mean(
                    [
                        a["screen_ndcg100"] - d["screen_ndcg100"]
                        for a, d in zip(full, degree)
                    ]
                ),
            }
        ],
    )
    print(checkpoint)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--eight", action="store_true")
    parser.add_argument("--worlds", nargs=2, type=int)
    args = parser.parse_args()
    accepted, records = stability(args.length, args.eight)
    print("Training-length criterion passed:", accepted, records[:2])
    if args.worlds:
        assert accepted
        summarize(args.length, *args.worlds)
