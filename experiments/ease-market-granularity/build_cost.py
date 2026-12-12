"""Isolated CPU build costs with all decisions fixed. Timers start with an in-memory binary graph."""

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from arms import Branch, groups_for, pool_small
from common import CACHE, OUT, array_hash, digest, load, save_json
from compact import learned_groups
from context import base_data, training_model
from external_fit import reference_table
from graph import restricted, walk
from incidence import encode
from nulls import fit_bank
from operating import propagation_rules, selected
from package_models import prices
from pivots import center_vector
from ranking import Scorer
from references import classes, draw_fit, pool
from serving import pack_linear, pack_propagation
from study import write_rows
from supplement import G
from tables import source_mean


def rss():
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) * 1024


def one(name, job):
    x, _market = base_data(name)
    weight = load(OUT / name / "chosen-graphs.json")["walk"]
    rules = propagation_rules(name)
    ridge = load(OUT / name / "chosen-ease.json")["tuned"]["ridge"]
    selected_ease = load(OUT / name / "chosen-ease.json")["tuned"]
    volatile = {}
    cost = 0.0
    if job.startswith("incidence"):
        label = job.removeprefix("incidence_")
        base = rules.get(label)
        expected = load(OUT / name / "incidence.json")[label]["size"]
    elif job == "packaged_walk":
        expected = load(prices(name, "walk_centered_best"))["payload_bytes"]
    elif job == "tuned":
        expected = load(prices(name, "own_tuned"))["payload_bytes"]
    elif job == "conditional":
        assert name == "fsq"
        # D is timed separately and passed as an additional input for this row.
        d = reference_table(name, "degree")
        coef = load(OUT / name / "background.json")
        a, c, _ = coef["selection"]["primary"]["degree"]
        b = selected(name, "full")
        g = selected(name, G)
        expected = load(prices(name, G))["payload_bytes"]
    before = rss()
    clock = time.perf_counter
    start = clock()
    if job == "degree":
        assert name == "fsq"
        length = load(OUT / name / "degree.json")["length"]
        blank = np.zeros(x.shape[1], np.int32)
        with TemporaryDirectory(dir=CACHE / "fsq") as temp:
            k = Path(temp)
            for t in range(4):
                draw_fit(x, blank, k, 100, t, length, "margins")
            d = pool(k, range(4), length, classes(x.getnnz(axis=0), blank)[1])
            cost = clock() - start
            peak = rss()
        np.testing.assert_array_equal(d, reference_table(name, "degree"))
        return {
            "name": name,
            "job": job,
            "seconds": cost,
            "initial_peak": before,
            "peak": peak,
            "payload": d.nbytes,
            "verified": True,
        }
    if job.startswith("incidence"):
        blob = encode(x, weight["alpha"], weight["penalty"], base)
    elif job == "packaged_walk":
        f = x.getnnz(axis=0)
        w = restricted(walk(x, weight["alpha"]), f, weight["penalty"], 0)
        volatile["direct_seconds"] = clock() - start
        rule = rules["walk_centered_best"]
        w.data /= np.float32(center_vector(w, f).sum(dtype=float))
        blob = pack_propagation(w, f, rule["mode"], rule["count"], rule["lambda"], rule["nu"])
    elif job == "tuned":
        bank, _ = fit_bank(x, ridge)
        volatile["fit_seconds"] = clock() - start
        sc = Scorer(x, bank)
        blob = pack_linear(
            sc,
            None,
            selected_ease["a"],
            0.0,
            selected_ease["b"],
            Branch(explicit=sc.negative),
            "full",
        )
    elif job == "conditional":
        bank, _ = fit_bank(x, 256)
        volatile["fit_seconds"] = clock() - start
        sc = Scorer(x, bank)
        gamma = c * sc.scale(d)
        term = Branch(explicit=sc.negative)
        check = pack_linear(sc, d, a, gamma - b, b, term, "full")
        volatile["full_seconds"] = clock() - start
        volatile["full_payload"] = sum(arr.nbytes for arr in check.values())
        del check
        prior = clock()
        learned = learned_groups(x, sc, "visits", 64)
        code = pool_small(groups_for("both", sc.freq, learned), sc.freq)
        q = source_mean(sc.negative, code, sc.freq, sc.positive)
        blob = pack_linear(sc, d, a, gamma - g, g, Branch(groups=q), G)
        volatile["group_steps_seconds"] = clock() - prior
        volatile["codes_hash"] = array_hash(code)
    else:
        raise ValueError(job)
    cost = clock() - start
    peak = rss()
    payload = sum(arr.nbytes for arr in blob.values())
    rec = dict(
        name=name,
        job=job,
        seconds=cost,
        initial_peak=before,
        peak=peak,
        payload=payload,
        expected=expected,
        verified=payload == expected,
        **volatile,
    )
    if job == "conditional":
        rec["full_payload_matches"] = (
            volatile["full_payload"] == load(prices(name, "full"))["payload_bytes"]
        )
    if job in ("conditional", "tuned"):
        official = training_model(name, 256 if job == "conditional" else ridge)
        diff = (bank - official).tocsr()
        rec["changed_entries"] = diff.nnz
        rec["max_coefficient_gap"] = float(abs(diff.data).max(initial=0.0))
    return rec


def suite():
    cases = []
    for name in ("fsq", "bright", "yelp"):
        cases.extend(
            (name, j)
            for j in (
                "packaged_walk",
                "incidence_graph_walk",
                "incidence_walk_centered_best",
                "incidence_walk_static_centered",
                "tuned",
            )
        )
    cases.extend([("fsq", "degree"), ("fsq", "conditional")])
    out = OUT / "timing"
    rows = []
    for name, j in cases:
        file = out / "build" / f"{name}-{j}.json"
        if not file.is_file():
            command = [sys.executable, str(Path(__file__).resolve()), "--case", name, j]
            rec = json.loads(subprocess.check_output(command, text=True))
            save_json(file, rec)
        v = load(file)
        print(name, j, v["seconds"], v["peak"], v["verified"], flush=True)
        rows.append(v)
    fields = sorted(set().union(*(r.keys() for r in rows)))
    write_rows(out / "build.csv", [{k: r.get(k, "") for k in fields} for r in rows])
    save_json(
        out / "build-conditions.json",
        {
            "blas": os.getenv("OPENBLAS_NUM_THREADS"),
            "omp": os.getenv("OMP_NUM_THREADS"),
            "available": sorted(os.sched_getaffinity(0)),
            "script": digest(Path(__file__)),
            "cpu": load(out / "machine.json")["cpu"],
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", nargs=2)
    args = parser.parse_args()
    if args.case:
        print(json.dumps(one(*args.case)))
    else:
        suite()
