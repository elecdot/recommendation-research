"""Isolate thread sensitivity in geographic projections, attribution and matched ranking."""

import argparse
import os
import tempfile
from pathlib import Path

import attribution
import geography
import placebos
from common import CACHE, OUT, digest, read, yelp_cohorts
from context import context
from study import write_rows


def check():
    threads = int(os.environ["OPENBLAS_NUM_THREADS"])
    omp = int(os.environ["OMP_NUM_THREADS"])
    rows = []
    with tempfile.TemporaryDirectory(prefix="ease-placebo-") as d:
        root = Path(d)
        for module in (attribution, placebos, geography):
            module.OUT = root
            module.WORK = root / "private"
        (root / "development").mkdir()
        (root / "private/0").mkdir(parents=True)
        attribution.main()
        placebos.main()
        ctx = context("yelp")
        screen, held = yelp_cohorts()
        geography.mapped(ctx, held)
        geography.information(ctx, held)
        geography.label_controls(ctx, screen, held)
        for p in sorted((root / "development").glob("*.csv")):
            master = OUT / "development" / p.name
            ref = read(master)
            new = read(p)
            for key in new[0]:
                changes = []
                for a, b in zip(ref, new, strict=True):
                    if a[key] != b[key]:
                        changes.append(abs(float(a[key]) - float(b[key])))
                if any(changes):
                    rows.append(
                        {
                            "blas": threads,
                            "omp": omp,
                            "file": p.name,
                            "byte_equal": False,
                            "column": key,
                            "rows": len(new),
                            "changes": len(changes),
                            "max_abs": max(changes),
                        }
                    )
            identical = digest(master) == digest(p)
            if not any(r["file"] == p.name for r in rows):
                rows.append(
                    {
                        "blas": threads,
                        "omp": omp,
                        "file": p.name,
                        "byte_equal": identical,
                        "column": "",
                        "rows": len(new),
                        "changes": 0,
                        "max_abs": 0.0,
                    }
                )
            print(p.name, "same bytes", identical, flush=True)
    write_rows(OUT / "posthoc" / f"replay-geography-{threads}-{omp}.csv", rows)


def recheck(task):
    import external_masks
    import utility

    threads = int(os.environ["OPENBLAS_NUM_THREADS"])
    assert int(os.environ["OMP_NUM_THREADS"]) == threads
    rows = []
    with tempfile.TemporaryDirectory(prefix="ease-tables-") as d:
        root = Path(d)
        if task == "conditioned":
            external_masks.OUT = root
            external_masks.tune("yelp")
            files = [(root / "yelp/conditioned.json", OUT)]
        else:
            utility.OUT = utility.CACHE = root
            role = "chronology" if task == "chronology" else "test"
            utility.main("fsq", role)
            files = [(p, OUT) for p in sorted((root / f"assessment/fsq-{role}").glob("*.csv"))]
            assert len(files) == 5
            files.append((root / f"fsq/events/{role}/utility.npz", CACHE))
        for p, dest in files:
            path = p.relative_to(root)
            expected = digest(dest / path)
            actual = digest(p)
            rows.append(
                {
                    "path": str(path),
                    "threads": threads,
                    "expected": expected,
                    "actual": actual,
                    "match": expected == actual,
                }
            )
            print(task, path, expected == actual, flush=True)
    write_rows(OUT / "posthoc" / f"replay-{task}-{threads}.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recheck", choices=("conditioned", "utility", "chronology"))
    args = parser.parse_args()
    if args.recheck:
        recheck(args.recheck)
    else:
        check()
