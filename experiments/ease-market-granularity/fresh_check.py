"""Private, disposable checkout for checking ingestion, masks, and inherited screening byte identities."""

import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from common import HERE, ROOT, digest, load, save_json
from reproduce import isolated


def main():
    with TemporaryDirectory(prefix="ease-clean-check-") as root:
        clone = Path(root) / "copy"
        isolated(clone)
        folder = clone / HERE.relative_to(ROOT)
        marker = load(clone / "artifacts/ease-market-granularity/isolated-replay.json")

        def step(script, threads=1, blas=None):
            env = os.environ.copy()
            env.update(OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(blas or threads))
            for key in ("EASE_ARTIFACT_DIR", "EASE_RESULTS_DIR"):
                env.pop(key, None)
            bits = script.split()
            subprocess.run(
                [sys.executable, "-u", str(folder / bits[0]), *bits[1:]],
                cwd=clone,
                env=env,
                check=True,
            )

        step("reproduce.py run check cohorts sparse-cohort")
        step("fragment/cohorts.py")
        step("worlds.py screen --range 0 0 --workers 1", 4, 1)
        matches = []
        for name in (
            "results/fsq/split.json",
            "results/bright/split.json",
            "transfer/results/split.json",
            "fragment/results/split.json",
            "results/worlds/screen/00-pilot.json",
            "results/worlds/screen/00-margins.json",
        ):
            src = load(HERE / name)
            fresh = load(folder / name)
            same = digest(HERE / name) == digest(folder / name)
            if "worlds" in name:
                assert src["selection"] == fresh["selection"] and src["fold"] == fresh["fold"]
                assert src["empirical_sha256"] == fresh["empirical_sha256"]
                assert same
            else:
                assert src == fresh
            matches.append(
                {
                    "path": name,
                    "original": digest(HERE / name),
                    "replay": digest(folder / name),
                    "byte_identical": same,
                }
            )
        save_json(HERE / "replay-check.json", {"revision": marker["commit"], "compared": matches})
        print("Completed isolated comparison", [(r["path"], r["byte_identical"]) for r in matches])


if __name__ == "__main__":
    main()
