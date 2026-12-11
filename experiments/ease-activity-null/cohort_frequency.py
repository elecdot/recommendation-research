"""Measure null ranking headroom when the exact evaluation population frequencies are given."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, permutations, product
from multiprocessing import get_context

import numpy as np
from evaluation_null import cohort_margins, make_fold
from nulls import CACHE
from pure_null import CUTOFFS, RESULTS, popularity_ndcg, seeds
from ranking import validation_cohorts
from scipy.stats import t
from study import write_rows


def check_small_conditional_ranks():
    degrees = np.array([2, 2, 2, 1])
    rows = [2, 2, 3]
    states = [
        s
        for s in product(*(combinations(range(4), d) for d in rows))
        if [sum(j in row for row in s) for j in range(4)] == degrees.tolist()
    ]
    assert len(states) == 12
    discounts = 1 / np.log2([2, 3])

    def expected_dcg(order, counts):
        return sum(w * counts[j] for j, w in zip(order, discounts))

    strict = 0
    for u in range(len(rows)):
        for known in range(4):
            completions = [s for s in states if known in s[u]]
            if not completions:
                continue
            candidates = [j for j in range(4) if j != known]
            counts = {j: sum(j in s[u] for s in completions) for j in candidates}
            for i, j in permutations(candidates, 2):
                if degrees[i] >= degrees[j]:
                    assert counts[i] >= counts[j]
                    strict += counts[i] > counts[j]
            best = sorted(candidates, key=lambda i: -degrees[i])
            assert expected_dcg(best, counts) == max(
                expected_dcg(order, counts) for order in permutations(candidates)
            )
    assert strict > 0


def measure(world, length, margins):
    directory = CACHE / f"pure-null-{length}" / f"world-{world:03d}"
    record = json.loads((directory / "result.json").read_text())
    fold, meta = make_fold(margins, seeds(world, 6, 3), length)
    assert meta | {"cohort": "assessment"} == record["cohorts"][1]
    combined_item_counts = margins[1]
    supplied = popularity_ndcg(combined_item_counts, fold)
    with np.load(directory / "events.npz") as source:
        baseline, fit_pop = source["popularity_minus_degree"]
        rows = []
        for j, k in enumerate(CUTOFFS):
            rows.append(
                {
                    "world": world,
                    "k": k,
                    "degree_model": baseline[:, j].mean(),
                    "training_frequency": fit_pop[:, j].mean(),
                    "given_cohort_frequency": supplied[:, j].mean(),
                    "minus_degree_model": (supplied[:, j] - baseline[:, j]).mean(),
                    "minus_training_frequency": (supplied[:, j] - fit_pop[:, j]).mean(),
                }
            )
    return rows


def main(length, workers):
    check_small_conditional_ranks()
    margins = cohort_margins(validation_cohorts()[1])
    with ProcessPoolExecutor(
        max_workers=workers, mp_context=get_context("spawn")
    ) as pool:
        jobs = [pool.submit(measure, w, length, margins) for w in range(1, 25)]
        rows = [r for job in jobs for r in job.result()]
    write_rows(RESULTS / "given-cohort-frequency.csv", rows)
    summary = []
    for k in CUTOFFS:
        part = [r for r in rows if r["k"] == k]
        gaps = np.array([r["minus_degree_model"] for r in part])
        width = t.ppf(0.975, len(gaps) - 1) * gaps.std(ddof=1) / np.sqrt(len(gaps))
        summary.append(
            {
                "k": k,
                "worlds": len(part),
                "mean_degree": np.mean([r["degree_model"] for r in part]),
                "mean_training_frequency": np.mean(
                    [r["training_frequency"] for r in part]
                ),
                "mean_given_cohort_frequency": np.mean(
                    [r["given_cohort_frequency"] for r in part]
                ),
                "mean_gap": gaps.mean(),
                "gap_lo": gaps.mean() - width,
                "gap_hi": gaps.mean() + width,
                "min_gap": gaps.min(),
                "max_gap": gaps.max(),
            }
        )
    write_rows(RESULTS / "given-cohort-frequency-summary.csv", summary)
    print(summary[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=128)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    main(args.length, args.workers)
