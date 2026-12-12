"""Single-thread CPU cost of complete, warmed top-100 service on validation requests."""

import argparse
import os
import platform
import resource
import subprocess
import sys
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from common import CACHE, HERE, OUT, array_hash, digest, load, save_arrays, save_json
from context import TASKS, development
from incidence import MATCH, Factorized, path
from package_models import prices
from serving import Runtime
from study import write_rows
from supplement import CITY, CORRECTED, G

FLEET = (
    "background",
    "full",
    "full-int8",
    "support:mean",
    CITY,
    "group:exact",
    CORRECTED,
    G,
    G + "-int8",
    "gate-free",
    "prune:rows:0.25",
    "matched:rows",
    "matched:rows-int8",
    "own_tuned",
    "own_tuned-int8",
    "P",
    "P-int8",
    "svd",
    "positive_group",
    "degree_best",
    "graph_walk",
    "graph_walk-int8",
    "graph_compact_walk",
    "graph_nnridge",
    "ease_pure_best",
    "ease_centered_128",
    "ease_centered_128-int8",
    "ease_centered_best",
    "ease_centered_all",
    "static_centered",
    "walk_pure_best",
    "walk_single",
    "walk_centered_all",
    "walk_centered_best",
    "walk_centered_best-int8",
    "walk_static_centered",
    *("incidence_" + k for k in MATCH),
)
ROOT = OUT / "timing"
ROUNDS = 9
COUNT = 512


def read_model(name, key):
    if key.startswith("incidence_"):
        label = key[len("incidence_") :]
        file = path(name, label)
        assert load(OUT / name / "incidence.json")[label]["sha256"] == digest(file)
        model = Factorized.read(file)
    else:
        file = CACHE / name / "packed" / (key.replace(":", "-") + ".npz")
        assert load(prices(name, key))["file_sha256"] == digest(file)
        model = Runtime.read(file)
    return model, file.stat().st_size


def system():
    cpu = next(
        line.split(":", 1)[1].strip()
        for line in Path("/proc/cpuinfo").read_text().splitlines()
        if line.startswith("model name")
    )
    cores = sorted(os.sched_getaffinity(0))
    selected = cores[2 if len(cores) > 2 else 0]
    os.sched_setaffinity(0, {selected})
    assert os.getenv("OPENBLAS_NUM_THREADS") == os.getenv("OMP_NUM_THREADS") == "1"
    return {
        "system": platform.platform(),
        "cpu": cpu,
        "affinity": selected,
        "available": cores,
        "python": sys.version,
        "numpy": np.__version__,
        "compiler": subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
        "flags": "-std=c++17 -O3 -ffp-contract=off -fPIC -shared",
        "serving_threads": 1,
        "blas_threads": 1,
        "rounds": ROUNDS,
        "users": COUNT,
        "K": 100,
        "source": {
            name: digest(HERE / name)
            for name in ("incidence.py", "incidence.cpp", "serving.py", "serve.cpp", "benchmark.py")
        },
    }


def peak():
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * 1024


def one(name, key):
    data = development(name, "validation").h[:COUNT]
    before = peak()
    model, file = read_model(name, key)
    loaded = peak()
    _, _, scratch, _ = model.predict(data, 100)
    measured = peak()
    return {
        "payload": model.payload(),
        "file_bytes": file,
        "scratch_bytes": int(scratch),
        "before": before,
        "after_load": loaded,
        "after_requests": measured,
    }


def measure_rss(name):
    import json

    rows = []
    for key in (
        "background",
        "full",
        "full-int8",
        G,
        "own_tuned",
        "graph_walk",
        "ease_centered_128",
        "walk_centered_best",
        "walk_centered_all",
        "walk_static_centered",
        *("incidence_" + k for k in MATCH),
    ):
        call = [sys.executable, str(Path(__file__).resolve()), "one", name, "--label", key]
        result = json.loads(subprocess.check_output(call, text=True))
        rows.append(dict(label=key, **result))
    write_rows(ROOT / f"{name}-peak.csv", rows)


def report(name):
    x = development(name, "validation").h
    rng = np.random.default_rng(929875)
    idx = rng.permutation(x.shape[0])[:COUNT]
    h = x[idx].tocsr()
    jobs = []
    sizes = []
    hits = {}
    for label in FLEET:
        model, size = read_model(name, label)
        keys, _, scratch, _ = model.predict(h, 100)
        hits[label] = keys
        sizes.append(
            {
                "label": label,
                "payload": model.payload(),
                "file_bytes": size,
                "scratch_bytes": int(scratch),
            }
        )
        jobs.append(model)
    times = np.empty((len(jobs), ROUNDS, COUNT))
    rounds = []
    for it in range(ROUNDS):
        order = rng.permutation(COUNT)
        subset = h[order]
        for pos, j in enumerate(rng.permutation(len(jobs))):
            model = jobs[j]
            label = FLEET[j]
            model.predict(subset[:16], 100)
            start = time.perf_counter_ns()
            ids, t, scratch, _ = model.predict(subset, 100)
            us = (time.perf_counter_ns() - start) * 1e-3 / COUNT
            np.testing.assert_array_equal(ids, hits[label][order])
            assert scratch == sizes[j]["scratch_bytes"]
            times[j, it, order] = t
            rounds.append(
                {
                    "round": it,
                    "position": pos,
                    "label": label,
                    "mean_us": t.mean(),
                    "median_us": np.median(t),
                    "p95_us": np.quantile(t, 0.95),
                    "wall_batch_per_row_us": us,
                }
            )
        print(name, "round", it, flush=True)
    # Fresh calls include the Python wrapper, memory allocation and release of each workspace.
    requests = [h[i : i + 1] for i in range(COUNT)]
    wall = np.empty((len(jobs), COUNT))
    for j in rng.permutation(len(jobs)):
        label = FLEET[j]
        model = jobs[j]
        for i in rng.permutation(COUNT):
            tick = time.perf_counter_ns()
            ids, _s, _, _ = model.predict(requests[i], 100)
            wall[j, i] = (time.perf_counter_ns() - tick) * 1e-3
            np.testing.assert_array_equal(ids[0], hits[label][i])
    out = []
    for i, model in enumerate(jobs):
        t = times[i]
        r = t.mean(1)
        out.append(
            dict(
                **sizes[i],
                mean_us=t.mean(),
                median_us=np.median(t),
                p95_us=np.quantile(t, 0.95),
                p99_us=np.quantile(t, 0.99),
                median_round_mean_us=np.median(r),
                min_round_mean_us=r.min(),
                max_round_mean_us=r.max(),
                users_per_second=1e6 / t.mean(),
                single_call_mean_us=wall[i].mean(),
                single_call_median_us=np.median(wall[i]),
                single_call_p95_us=np.quantile(wall[i], 0.95),
            )
        )
    compare = []
    for i, j in combinations(range(len(jobs)), 2):
        per_round = times[i].mean(1) / times[j].mean(1)
        compare.append(
            {
                "a": FLEET[i],
                "b": FLEET[j],
                "ratio": times[i].mean() / times[j].mean(),
                "median": np.median(per_round),
                "min": per_round.min(),
                "max": per_round.max(),
                "wins": int((per_round < 1).sum()),
                "single_call_ratio": wall[i].mean() / wall[j].mean(),
            }
        )
    save_arrays(CACHE / name / "timing.npz", keys=np.array(FLEET), times=times, single=wall)
    write_rows(ROOT / f"{name}.csv", out)
    write_rows(ROOT / f"{name}-rounds.csv", rounds)
    write_rows(ROOT / f"{name}-ratios.csv", compare)
    save_json(
        ROOT / f"{name}-inputs.json",
        {
            "validation_rows": array_hash(idx),
            "histories": array_hash(h.indptr, h.indices),
            "history_mean": h.nnz / len(idx),
            "latency_archive": digest(CACHE / name / "timing.npz"),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("one", "rss", "timing"))
    parser.add_argument("names", nargs="+", choices=TASKS)
    parser.add_argument("--label")
    args = parser.parse_args()
    ROOT.mkdir(parents=True, exist_ok=True)
    meta = system()
    if args.mode == "one":
        import json

        print(json.dumps(one(args.names[0], args.label)))
    else:
        if args.mode == "timing":
            save_json(ROOT / "machine.json", meta)
        for name in args.names:
            (report if args.mode == "timing" else measure_rss)(name)
