"""Explain numerical differences in a second build without modifying either set of scores."""

import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from common import OUT, ROOT, digest, load, save_arrays
from study import write_rows
from worlds import (
    BANKS,
    WORK,
    Scorer,
    cohort,
    degree_reference,
    evaluate,
    screen_model,
    training,
)


def check_all():
    """Recompute all candidate values, including numerically insensitive ones, from fitted graphs."""
    assert os.environ["OPENBLAS_NUM_THREADS"] == "1" and os.environ["OMP_NUM_THREADS"] == "2"
    rows = []
    with TemporaryDirectory(prefix="ease-screen-") as root:
        for w in range(1, 4):
            sc = Scorer(*training(w))
            fold = cohort(w, "screen")
            for k in BANKS:
                d = degree_reference(sc, k)
                rec, scores = screen_model(sc, fold, d, sc.scale(d))
                path = Path(root) / "all-points.npz"
                save_arrays(
                    path,
                    rules=np.asarray(list(scores), np.float64),
                    scores=np.asarray(list(scores.values())),
                )
                original = load(OUT / "worlds" / "screen" / f"{w:02}-{k}.json")
                for field, value in json.loads(json.dumps(rec)).items():
                    assert original[field] == value
                assert digest(path) == original["scores_sha256"]
                rows.append(
                    {
                        "world": w,
                        "reference": k,
                        "count": len(scores),
                        "blas": 1,
                        "omp": 2,
                        "sha256": digest(path),
                    }
                )
                print(w, k, len(scores), "scores match byte for byte", flush=True)
    write_rows(OUT / "posthoc/replay-full-screens.csv", rows)


def check(dest):
    assert os.environ["OPENBLAS_NUM_THREADS"] == "1"
    path = Path(dest) / WORK.relative_to(ROOT)
    values = []
    for w in range(1, 4):
        observed = Scorer(*training(w))
        f = cohort(w, "screen")
        for k in BANKS:
            new = path / str(w) / f"screen-{k}.npz"
            original = WORK / str(w) / new.name
            record = OUT / "worlds" / "screen" / f"{w:02}-{k}.json"
            meta = load(record)
            other = load(Path(dest) / record.relative_to(ROOT))
            assert meta.pop("scores_sha256") == digest(original)
            assert other.pop("scores_sha256") == digest(new)
            assert meta == other
            with np.load(original) as a, np.load(new) as b:
                np.testing.assert_array_equal(a["rules"], b["rules"])
                diff = abs(a["scores"] - b["scores"])
                chosen = diff > 0
                assert len(diff) == 4338 and np.all(np.isfinite(diff))
                if chosen.any():
                    d = degree_reference(observed, k)
                    result = evaluate(
                        observed, f, d, observed.scale(d), [tuple(v) for v in a["rules"][chosen]]
                    )[0][:, 0]
                    np.testing.assert_array_equal(result, a["scores"][chosen])
                values.append(
                    {
                        "world": w,
                        "reference": k,
                        "candidates": len(diff),
                        "two_thread_differences": int(chosen.sum()),
                        "largest": float(diff.max()),
                        "single_thread_remaining": 0,
                    }
                )
    write_rows(OUT / "posthoc/replay-early-screens.csv", values)
    print(
        "Individually checked",
        sum(r["two_thread_differences"] for r in values),
        "changed settings.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("clone", nargs="?")
    parser.add_argument(
        "--all", action="store_true", help="Verify all six arrays from the original fits."
    )
    args = parser.parse_args()
    if bool(args.clone) == args.all:
        parser.error("Supply either a two-thread clone or --all.")
    if args.all:
        check_all()
    else:
        check(args.clone)
