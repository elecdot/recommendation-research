"""Repeat every development slope fit in an isolated, unsealed checkout with one BLAS thread.

Used only when diagnosing the early replay. Version a339086 of the normal driver already uses
one BLAS thread. Previously generated files stay under the private artifact tree.
"""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from reproduce import ART, MARKER, PATH, ROOT

FOLDERS = ("slopes", "gates", "restore", "boundary", "propagation")


def repeat(destination, platform):
    clone = Path(destination).resolve()
    proof = json.loads((clone / MARKER.relative_to(ROOT)).read_text())
    if clone == ROOT or proof["source"] != str(ROOT) or proof["clone"] != str(clone):
        raise ValueError("This job needs a separate local study checkout")
    here = clone / PATH
    result = here / "results" / platform
    cache = clone / ART.relative_to(ROOT)
    saved = cache / "calibration-sensitivity" / platform
    assert not (result / "pre-assessment.json").exists()
    assert not (result / "test-cohort.json").exists()
    assert not (cache / platform / "test").exists()
    assert (result / "models.csv").is_file()
    if not (saved / "ready").exists():
        saved.mkdir(exist_ok=True, parents=True)
        for f in (*FOLDERS, "identity.csv"):
            old = result / f
            target = saved / f
            if not old.exists():
                continue
            assert old.resolve() == old and target.resolve().is_relative_to(clone)
            assert not target.exists()
            old.rename(target)
        (saved / "ready").write_text("Previous numerical settings, before any assessment.\n")
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="1")
    jobs = [
        [
            "develop.py",
            platform,
            "--steps",
            "slopes",
            "extra",
            "restore",
            "gates",
            "boundary",
            *([] if (result / "identity.csv").is_file() else ["identity"]),
            "ease",
            "walk",
            "degree",
            "group",
        ],
        ["walk_static.py", platform],
        ["pivot_controls.py", platform],
        ["package_models.py", platform],
    ]
    for file, *args in jobs:
        subprocess.run(
            [sys.executable, "-u", str(here / file), *args], check=True, cwd=clone, env=env
        )
    for f in FOLDERS:
        prev = sorted(k.relative_to(saved) for k in (saved / f).rglob("*.json"))
        current = sorted(k.relative_to(result) for k in (result / f).rglob("*.json"))
        assert prev == current
    print(platform, "repeated calibration, compiled configuration and files verified", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("clone")
    p.add_argument("platforms", nargs="+", choices=("fsq", "bright"))
    args = p.parse_args()
    for platform in args.platforms:
        repeat(args.clone, platform)
