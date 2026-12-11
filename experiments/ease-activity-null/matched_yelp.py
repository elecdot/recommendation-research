"""Replay the real Yelp development comparison with the four terminal degree tables."""

import argparse
import csv
import json

import numpy as np
from chain_stability import ARCHIVE, CHAINS, EXTRA
from nulls import CACHE, DATA, OUT, SEEDS
from pure_null import score_world
from ranking import Scorer, load_fold, validation_cohorts
from study import write_rows


def main(length, second=False):
    sc = Scorer()
    tables = []
    provenance = []
    for seed in EXTRA if second else CHAINS:
        with np.load(ARCHIVE / f"{seed}-{length}.npz") as saved:
            np.testing.assert_array_equal(saved["degree"], sc.degree)
            tables.append(saved["mean"])
            provenance.append(json.loads(str(saved["metadata"]))["graph_sha256"])
    result, _ = score_world(sc, *validation_cohorts(), np.mean(tables, axis=0))
    dest = OUT / ("matched-yelp-second" if second else "matched-yelp")
    for field in ("choices", "effects", "grid"):
        write_rows(dest / f"{field}.csv", result[field])
    (dest / "run.json").write_text(
        json.dumps(
            {
                "scale": result["scale"],
                "reference_length": length,
                "reference_graphs": provenance,
            },
            indent=2,
        )
        + "\n"
    )
    print([r for r in result["effects"] if r["k"] == 100], flush=True)


def compare_degree_choices(length):
    """Rescore the three nominated backgrounds on the screen only, with each pooled table."""
    specs = {
        "pilot": (OUT, "selection.csv", [CACHE / f"null-{s}.npz" for s in SEEDS]),
        "first": (
            OUT / "matched-yelp",
            "grid.csv",
            [ARCHIVE / f"{s}-{length}.npz" for s in CHAINS],
        ),
        "second": (
            OUT / "matched-yelp-second",
            "grid.csv",
            [ARCHIVE / f"{s}-{length}.npz" for s in EXTRA],
        ),
    }
    rules = set()
    grids = {}
    for name, (folder, grid_file, _) in specs.items():
        with (folder / "choices.csv").open() as stream:
            winner = next(
                r for r in csv.DictReader(stream) if r["family"] == "degree_null"
            )
            rules.add(tuple(float(winner[k]) for k in ("a", "c", "b")))
        with (folder / grid_file).open() as stream:
            grids[name] = {
                tuple(float(r[k]) for k in ("a", "c", "b"))
                for r in csv.DictReader(stream)
            }
    rules = sorted(rules)
    sc = Scorer()
    screen = load_fold(DATA, "val", 1024)
    rows = []
    for name, (_, _, files) in specs.items():
        tables = []
        for path in files:
            with np.load(path) as f:
                tables.append(f["mean"])
        pooled = np.mean(tables, axis=0)
        scores = sc.evaluate(screen, pooled, sc.scale(pooled), rules, [100]).mean(0)[
            :, 0
        ]
        for rule, value in zip(rules, scores):
            rows.append(
                {
                    "reference": name,
                    "a": rule[0],
                    "c": rule[1],
                    "b": rule[2],
                    "in_original_search": rule in grids[name],
                    "screen_ndcg100": value,
                }
            )
    write_rows(OUT / "degree-choice-sensitivity.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument(
        "--second",
        action="store_true",
        help="use the independent second block of four chains",
    )
    parser.add_argument(
        "--compare-choices",
        action="store_true",
        help="compare nominated backgrounds on original screening users",
    )
    args = parser.parse_args()
    if args.compare_choices:
        compare_degree_choices(args.length)
    else:
        main(args.length, args.second)
