"""Regenerate one archived world from input margins and compare grids and user-level events."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from analyze_null import audit
from evaluation_null import cohort_margins
from nulls import CACHE, DATA
from pure_null import CUTOFFS, RESULTS, run_world, source_digest
from ranking import validation_cohorts
from scipy import sparse


def replay(world, length):
    folder = f"world-{world:03d}"
    original = CACHE / f"pure-null-{length}" / folder
    reference = audit(world, original)
    x = sparse.load_npz(DATA / "fit-full.npz")
    margins = x.getnnz(axis=1), x.getnnz(axis=0)
    cohorts = [cohort_margins(fold) for fold in validation_cohorts()]
    with TemporaryDirectory(prefix="ease-world-replay-") as temp:
        root = Path(temp)
        repeated = run_world(world, length, root, margins, cohorts, source_digest())
        assert repeated["cohorts"] == reference["cohorts"]
        assert [r["graph_sha256"] for r in repeated["fits"]] == [
            r["graph_sha256"] for r in reference["fits"]
        ]
        for a, b in zip(repeated["fits"], reference["fits"]):
            assert (a["retained"], a["negative"]) == (b["retained"], b["negative"])
            np.testing.assert_allclose(a["cutoff"], b["cutoff"], rtol=1e-6)
        reference_grid = {
            (r["a"], r["c"], r["b"]): r["ndcg100"] for r in reference["grid"]
        }
        repeated_grid = {
            (r["a"], r["c"], r["b"]): r["ndcg100"] for r in repeated["grid"]
        }
        assert repeated_grid.keys() == reference_grid.keys()
        grid_error = max(abs(repeated_grid[r] - v) for r, v in reference_grid.items())
        assert grid_error < 2e-6
        for a, b in zip(repeated["choices"], reference["choices"]):
            assert all(a[k] == b[k] for k in ("family", "a", "c", "b"))
        maxima = np.zeros(len(CUTOFFS))
        with (
            np.load(original / "events.npz") as first,
            np.load(root / folder / "events.npz") as second,
        ):
            assert set(first.files) == set(second.files)
            for key in first.files:
                difference = abs(first[key] - second[key])
                maxima = np.maximum(maxima, difference.max(axis=(0, 1)))
                np.testing.assert_allclose(
                    first[key].mean(1), second[key].mean(1), atol=2e-6, rtol=0
                )
        record = {
            "world": world,
            "length": length,
            "identical_training_graphs": len(repeated["fits"]),
            "identical_evaluation_cohorts": len(repeated["cohorts"]),
            "identical_winning_rules": len(repeated["choices"]),
            "screened_rules": len(repeated_grid),
            "max_abs_screen_mean_error": grid_error,
            "max_abs_user_ndcg_error": dict(zip(map(str, CUTOFFS), maxima)),
        }
    (RESULTS / f"replay-world-{world}.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
    print(record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--world", type=int, default=1)
    parser.add_argument("--length", type=int, default=128)
    args = parser.parse_args()
    replay(args.world, args.length)
