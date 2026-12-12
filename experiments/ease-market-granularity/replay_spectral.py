"""Replay the BLAS-sensitive development controls in a private, not-yet-sealed check-out.

This audit is optional. The normal runner already pins BLAS for the affected fits.
The previous sensitivity run stays available in the private artifact tree.
"""

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

from reproduce import ART, MARKER, PATH, ROOT


def main(destination, name):
    clone = Path(destination).resolve()
    if clone == ROOT:
        raise ValueError("A separate replay clone is required")
    marker = clone / MARKER.relative_to(ROOT)
    proof = json.loads(marker.read_text())
    if proof["source"] != str(ROOT) or proof["clone"] != str(clone):
        raise ValueError("Not a replay of this checkout")
    here = clone / PATH
    result = here / "results" / name
    cache = clone / ART.relative_to(ROOT)
    before = cache / "two-thread" / name
    assert not (result / "pre-assessment.json").exists()
    assert not (cache / name / "test").exists()

    # The future test generator uses none of these runners until calibration has finished.
    def move(path):
        target = before / path.relative_to(clone)
        if not path.is_file() or target.exists():
            return
        assert path.resolve().is_relative_to(clone)
        target.parent.mkdir(parents=True, exist_ok=True)
        path.rename(target)

    if not (before / "ready").exists():
        assert (result / "models.csv").exists()
        for file in sorted((result / "prices").glob("*.json")):
            label = json.loads(file.read_text())["label"]
            if (
                label.startswith(
                    ("rank:", "rank_mask:", "matched:rank", "group:negative-", "alt:negative-")
                )
                or label == "svd"
            ):
                for directory in ("prices", "slopes", "boundary/slopes"):
                    move(result / directory / file.name)
                move(cache / name / "packed" / (file.stem + ".npz"))
        for file in ("basis/negative-256.npz", "whole/svd.npz"):
            move(cache / name / file)
        for file in ("models.csv", "user-graph-grid.csv", "user-graphs.json"):
            move(result / file)
        (before / "ready").write_text(
            "Only numerical sensitivity artifacts, prior to opening profiles.\n"
        )
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1")
    for step in (
        ["calibration.py", name, "slopes"],
        ["supplement.py", name, "extra"],
        ["boundary.py", name],
        ["user_graph.py", name],
        ["package_models.py", name],
    ):
        subprocess.run(
            [sys.executable, "-u", str(here / step[0]), *step[1:]], cwd=clone, env=env, check=True
        )

    def models(path):
        with path.open() as f:
            return {r["label"]: r for r in csv.DictReader(f)}

    source = models(ROOT / PATH / "results" / name / "models.csv")
    for variant, path in (
        ("before", before / (result / "models.csv").relative_to(clone)),
        ("after", result / "models.csv"),
    ):
        data = models(path)
        assert list(data) == list(source)
        diff = [k for k in data if source[k]["file_sha256"] != data[k]["file_sha256"]]
        error = max(
            abs(float(data[k]["valid_ndcg100"]) - float(source[k]["valid_ndcg100"])) for k in data
        )
        print(
            name,
            variant,
            "mismatched packages",
            len(diff),
            "max validation shift",
            error,
            flush=True,
        )
        if variant == "after":
            print(diff, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("clone")
    parser.add_argument("platform", choices=("fsq", "yelp", "bright"))
    options = parser.parse_args()
    main(options.clone, options.platform)
