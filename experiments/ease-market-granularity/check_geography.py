"""Isolate thread sensitivity in descriptive Yelp label projections and rank attributions."""

import os
import tempfile
from pathlib import Path

import attribution
import geography
import placebos
from common import OUT, digest, read, yelp_cohorts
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


if __name__ == "__main__":
    check()
