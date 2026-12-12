"""List the experiment graph or run it in an isolated local clone, never over published results."""

import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PATH = HERE.relative_to(ROOT)
ART = ROOT / "artifacts/ease-market-granularity"
MARKER = ART / "isolated-replay.json"


def isolated(dest):
    """Only checked-in code is copied. Raw inputs are linked, not uploaded or duplicated."""
    dest = Path(dest).absolute()
    if dest.exists() or dest.is_relative_to(ROOT):
        raise ValueError("Choose a new directory outside the source repository.")
    inputs = [
        Path("artifacts/ease-negative-weights"),
        Path("artifacts/ease-activity-null"),
        Path("artifacts/ease-market-granularity/sources"),
    ]
    for group in ("yelp2018", "gowalla"):
        optional = Path("third_party/LightGCN-PyTorch/data") / group
        if (ROOT / optional).is_dir():
            inputs.append(optional)
    for v in inputs:
        if not (ROOT / v).is_dir():
            raise FileNotFoundError(ROOT / v)
    subprocess.run(
        ["git", "clone", "--local", "--no-hardlinks", "--", str(ROOT), str(dest)], check=True
    )
    sub = dest / PATH
    check = dest / MARKER.relative_to(ROOT)
    check.parent.mkdir(parents=True, exist_ok=True)
    # Move only the fresh copy of the recorded outputs out of the computation paths.
    for path, label in (
        (sub / "results", "published"),
        (sub / "fragment/results", "published-fragment"),
        (sub / "transfer/results", "published-transfer"),
    ):
        path.rename(check.parent / label)
        path.mkdir(exist_ok=False)
        ignore = check.parent / label / ".gitignore"
        if ignore.exists():
            shutil.copyfile(ignore, path / ignore.name)
    for src in inputs:
        target = dest / src
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            continue
        target.symlink_to((ROOT / src).resolve(), target_is_directory=True)
    check.write_text(
        json.dumps(
            {
                "clone": str(dest.resolve()),
                "source": str(ROOT.resolve()),
                "commit": subprocess.check_output(
                    ["git", "rev-parse", "HEAD"], cwd=dest, text=True
                ).strip(),
            },
            indent=2,
        )
        + "\n"
    )
    print("Local clone", dest, flush=True)


def stages():
    # Use modest parallelism. Each stage is sequential within this replay.
    yield (
        "check",
        [
            (1, s)
            for s in (
                "markets.py",
                "tables.py",
                "compact_checks.py",
                "pivots.py",
                "check_serving.py",
                "counterexamples.py",
                "exposure.py",
                "resolution.py check",
                "two_sides.py check",
                "dense.py check",
                "utility.py check",
                "certificate.py check",
                "recovery.py check",
                "fragment/fits.py check",
                "incidence.py check",
                "area_screen.py check",
            )
        ],
    )
    yield (
        "cohorts",
        [
            (1, f"{job}.py {name}")
            for name in ("bright", "fsq")
            for job in ("locations", "geo_cohorts")
        ],
    )
    yield (
        "markets",
        [
            (3, "references.py --workers 2"),
            (2, "stability.py"),
            (2, "stability.py --profiles"),
            (3, "worlds.py fit --workers 2"),
            (1, "worlds.py screen --range 0 0 --workers 1"),
            (1, "worlds.py screen --range 1 3 --workers 3"),
            (2, "worlds.py screen --range 4 24 --workers 3"),
            (1, "worlds.py lock"),
            (2, "local_search.py --workers 3"),
            (3, "world_effects.py --workers 2"),
            (1, "world_effects.py --summarize"),
            (3, "cross_worlds.py --workers 2"),
            (1, "cross_worlds.py --summarize"),
            (3, "thread_audit.py 3"),
            (2, "thread_audit.py 2"),
        ],
    )
    yield (
        "resolution",
        [
            (2, "resolution_fits.py support --workers 2"),
            (2, "resolution_fits.py worlds --workers 2"),
            (3, "resolution.py score --workers 2"),
            (1, "resolution.py summarize"),
        ],
    )
    yield (
        "diagnostics",
        [
            (3, "yelp_probe.py"),
            (3, "branch_probe.py --range 0 59"),
            (1, "attribution.py"),
            (1, "placebos.py"),
            (1, "geography.py"),
            (1, "geography.py --labels"),
            (3, "mechanism_paths.py"),
        ],
    )
    for name in ("yelp", "bright", "fsq"):
        yield (
            "fit-" + name,
            [
                (2, f"{s} {name}")
                for s in (
                    "develop.py",
                    "distortion.py",
                    "walk_static.py",
                    "pivot_controls.py",
                    "user_graph.py",
                    "package_models.py",
                    "matching.py",
                )
            ],
        )
    yield (
        "extra",
        [
            (3, "external_masks.py collect --workers 2"),
            (3, "external_masks.py tune --names yelp"),
            (2, "external_masks.py tune --names bright fsq"),
            (4, "dense.py bright fsq yelp"),
            (1, "certificate.py bright yelp fsq"),
            (2, "recovery.py sample bright fsq yelp"),
            (2, "recovery.py full bright yelp fsq"),
            (2, "two_sides.py bright fsq yelp"),
            (2, "stress.py bright fsq yelp"),
            (1, "incidence.py bright fsq yelp"),
            (1, "selection_audit.py"),
            (2, "preflight.py bright fsq yelp"),
        ],
    )
    yield (
        "pricing",
        [
            (1, "benchmark.py timing bright fsq yelp"),
            (1, "benchmark.py rss yelp fsq bright"),
            (4, "build_cost.py"),
        ],
    )
    yield (
        "freeze",
        [
            (2, "sealed.py seal yelp bright fsq"),
            (0, "main"),
            (2, "sealed.py prepare fsq bright yelp"),
            (1, "independent_checks.py membership bright fsq"),
        ],
    )
    yield (
        "score",
        [
            (4, "readout.py bright"),
            (
                1,
                "readout.py yelp --parts packed native relay expansion users competition sensitivity blocks",
            ),
            (4, "readout.py yelp --parts dense"),
            (1, "readout.py fsq --roles test chronology --parts packed"),
            (1, "suffix_packed.py"),
            (
                3,
                "readout.py fsq --parts native relay expansion users competition sensitivity blocks paths",
            ),
            (4, "readout.py fsq --parts dense"),
            (1, "inference.py yelp bright fsq"),
            (1, "independent_checks.py scores yelp bright fsq"),
        ],
    )
    yield (
        "explain",
        [
            (t, f"{s} {p}")
            for s in ("utility.py", "joint_support.py")
            for t, label, role in (
                (1, "yelp", "development"),
                (1, "bright", "test"),
                (2 if s == "utility.py" else 3, "fsq", "test"),
                (1 if s == "utility.py" else 2, "fsq", "chronology"),
            )
            for p in [label + (" --role " if s == "utility.py" else " ") + role]
        ]
        + [(2, "edge_calibration.py fsq bright yelp"), (1, "area_screen.py fsq bright yelp")],
    )
    yield (
        "contexts",
        [
            (1, "fragment/cohorts.py"),
            (2, "fragment/fits.py prepare --workers 2"),
            (1, "fragment/group_probe.py 1 2"),
            (2, "fragment/scorers.py --workers 3"),
            (2, "fragment/decision.py lock"),
            (0, "fragment"),
        ],
    )
    yield (
        "contexts-test",
        [(2, "fragment/decision.py test --workers 3"), (3, "fragment/label_checks.py --workers 2")],
    )
    yield (
        "additional",
        [
            (2, "reward_check.py yelp bright fsq fragment"),
            (1, "operating_extras.py pruning"),
            (1, "operating_extras.py time"),
            (2, "operating_extras.py assess"),
            (1, "residual_audit.py time"),
            (1, "residual_audit.py assess"),
        ],
    )
    yield "sparse-cohort", [(1, "transfer/population.py"), (1, "transfer/split.py")]
    yield (
        "sparse-fit",
        [
            (5, "transfer/banks.py fit calibrate"),
            (2, "transfer/geo.py"),
            (1, "transfer/runtime.py"),
            (2, "transfer/controls.py walk ease"),
            (3, "transfer/controls.py conditional"),
            (2, "transfer/assess.py seal"),
            (0, "transfer"),
        ],
    )
    yield (
        "sparse-test",
        [
            (1, "transfer/assess.py time"),
            (3, "transfer/assess.py assess"),
            (1, "transfer/audit_readout.py"),
            (1, "transfer/static_check.py"),
            (2, "transfer/review_controls.py transfer bright yelp"),
            (3, "transfer/review_controls.py fsq"),
            (1, "transfer/marker_mass.py"),
            (1, "verify_evidence.py"),
        ],
    )
    yield (
        "spatial",
        [
            (1, "transfer/spatial_check.py fit bright fsq"),
            (1, "transfer/spatial_check.py score bright fsq"),
            (1, "transfer/spatial_additions.py fit transfer bright fsq"),
            (1, "transfer/spatial_additions.py score transfer bright fsq"),
            (1, "transfer/count_audit.py fit bright transfer fsq"),
            (1, "transfer/count_audit.py score bright transfer fsq"),
            (1, "transfer/spatial_cost.py validate transfer bright fsq"),
            (1, "transfer/spatial_cost.py score transfer bright fsq"),
            (1, "transfer/spatial_cost.py depth transfer bright fsq"),
            (1, "verify_spatial.py --quality-only"),
        ],
    )
    yield (
        "spatial-pricing",
        [
            (1, "transfer/spatial_check.py time bright fsq"),
            (1, "transfer/spatial_cost.py time transfer bright fsq"),
            (1, "verify_spatial.py"),
        ],
    )


def freeze(which):
    paths = (
        [str(PATH / "results" / n / "pre-assessment.json") for n in ("yelp", "fsq", "bright")]
        if which == "main"
        else [str(PATH / which / "results/lock.json")]
    )
    for p in paths:
        if not (ROOT / p).exists():
            raise FileNotFoundError(p)

    def git(*args):
        subprocess.run(
            ["git", "-c", "user.name=Study replay", "-c", "user.email=replay@localhost", *args],
            cwd=ROOT,
            check=True,
        )

    git("add", "--", *paths)
    git("diff", "--cached", "--check", "--", *paths)
    git("diff", "--cached", "--stat", "--", *paths)
    if subprocess.run(
        ["git", "diff", "--cached", "--quiet", "--", *paths], cwd=ROOT, check=False
    ).returncode:
        git(
            "commit",
            "--only",
            "-m",
            "research(ease): freeze local replay of " + which,
            "--",
            *paths,
        )


def run(selected, execute, steps=None):
    all_jobs = dict(stages())
    if steps is not None:
        if len(selected) != 1:
            raise ValueError("Choose exactly one stage when using --steps.")
        first, last = steps
        if not (1 <= first <= last <= len(all_jobs[selected[0]])):
            raise ValueError("The inclusive step range must lie inside this stage.")
    if (
        execute
        and selected != ["check"]
        and (not MARKER.exists() or json.loads(MARKER.read_text())["clone"] != str(ROOT))
    ):
        raise RuntimeError("Use init first. Published workspaces are read-only to this runner.")
    for label in selected or all_jobs:
        for index, (threads, task) in enumerate(all_jobs[label], 1):
            if steps and not first <= index <= last:
                continue
            blas = 1 if label.startswith("fit-") or task.startswith("branch_probe.py") else threads
            omp = {
                "thread_audit.py 2": 3,
                "worlds.py screen --range 0 0 --workers 1": 4,
                "worlds.py screen --range 1 3 --workers 3": 2,
            }.get(task, threads)
            overrides = [
                f"({kind} {n})" for kind, n in (("BLAS", blas), ("OpenMP", omp)) if n != threads
            ]
            print(label, threads, task, *overrides, f"[{index}/{len(all_jobs[label])}]", flush=True)
            if not threads:
                if execute:
                    freeze(task)
                continue
            argv = shlex.split(task)
            program = HERE / argv[0]
            if not program.exists():
                raise FileNotFoundError(program)
            if not execute:
                continue
            args = [sys.executable, "-u", str(program), *argv[1:]]
            env = os.environ.copy()
            env.update(
                OPENBLAS_NUM_THREADS=str(blas),
                OMP_NUM_THREADS=str(omp),
            )
            for key in ("EASE_ARTIFACT_DIR", "EASE_RESULTS_DIR"):
                env.pop(key, None)
            subprocess.run(args, cwd=ROOT, env=env, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=("list", "init", "run"))
    p.add_argument("arguments", nargs="*")
    p.add_argument(
        "--steps",
        nargs=2,
        type=int,
        metavar=("FIRST", "LAST"),
        help="For one stage only, inclusive 1-based steps. Keep prerequisites in place.",
    )
    options = p.parse_args()
    if options.command == "init":
        if len(options.arguments) != 1 or options.steps:
            p.error("Supply the new clone's directory.")
        isolated(options.arguments[0])
    else:
        run(options.arguments, options.command == "run", options.steps)
