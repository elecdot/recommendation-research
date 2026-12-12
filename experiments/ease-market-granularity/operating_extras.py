"""Sensitivity of pruning conclusions to family size and a directly materialized full-plus-bonus rival."""

import argparse
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
from arms import Branch
from common import CACHE, KS, OUT, digest, load, read, save_arrays, save_json
from context import TASKS, context, development
from metrics import paired
from operating import propagation_rules, score_positions, selected
from pivots import get_operator
from readout import deployed, folder, read_events
from sealed import ROLES, open_role, verify
from serving import Runtime, pack_linear, pack_propagation, pack_sparse
from study import write_rows
from supplement import CORRECTED, G, make

EXTRAS = ("H", "walk_with_M", "ease_with_M")
REFERENCE = (
    "full",
    "full-int8",
    G,
    "background",
    "own_tuned",
    "graph_walk",
    "incidence_graph_walk",
    "walk_centered_best",
    "incidence_walk_centered_best",
    "walk_static_centered",
    "incidence_walk_static_centered",
    "walk_centered_all",
    "incidence_walk_centered_all",
)
TRIM = tuple(
    f"prune:{k}:{u}" for k in ("rows", "abs") for u in (0.015625, 0.03125, 0.0625, 0.125, 0.25)
)
DIR = OUT / "posthoc"


def compile_new(ctx, k):
    sc = ctx.sc
    if k == "H":
        z = make(ctx, CORRECTED, None)
        m = sc.negative - z.explicit
        assert m.nnz == sc.negative.nnz + z.explicit.nnz
        b = selected(ctx.name, "full")
        a, c = ctx.background
        return pack_linear(sc, ctx.degree, a, c - b, b, Branch(explicit=m), "full")
    kind = k.split("_")[0]
    arm = "centered" if kind == "ease" else "direct"
    spec = load(OUT / ctx.name / "stress" / f"{arm}.json")["with_M"]
    gain, penalty, b = spec["params"]
    count = propagation_rules(ctx.name)[
        "ease_centered_128" if kind == "ease" else "walk_centered_best"
    ]["count"]
    op = get_operator(ctx, kind)
    blob = pack_propagation(op, sc.freq, "hard", count, gain, -penalty)
    if b:
        pack_sparse(blob, "proxy", sc.negative * np.float32(b))
    return blob


def measure(name):
    core = load(OUT / "timing/machine.json")["affinity"]
    os.sched_setaffinity(0, {core})
    assert os.environ["OMP_NUM_THREADS"] == os.environ["OPENBLAS_NUM_THREADS"] == "1"
    ctx = context(name)
    models = {}
    pre = []
    for k in (*EXTRAS, *REFERENCE, *TRIM):
        if k in EXTRAS:
            instance = Runtime(compile_new(ctx, k))
            file = CACHE / name / "packed" / f"extra-review-{k}.npz"
            instance.save(file)
            models[k] = Runtime.read(file)
            pre.append(
                {
                    "model": k,
                    "hash": digest(file),
                    "stored_bytes": file.stat().st_size,
                    "logical_bytes": instance.payload(),
                }
            )
        else:
            models[k] = deployed(name, k)
    del ctx
    rng = np.random.default_rng(929875)
    valid = development(name, "validation").h
    h = valid[rng.permutation(valid.shape[0])[:512]].tocsr()
    traces = defaultdict(list)
    work = {}
    for k, model in models.items():
        work[k] = int(model.predict(h)[2])
    for _ in range(9):
        idx = rng.permutation(512)
        queries = h[idx]
        for k in rng.permutation(list(models)):
            model = models[k]
            model.predict(queries[:16])
            _ids, t, _, _ = model.predict(queries)
            traces[k].append(t[np.argsort(idx)])
    prices = []
    for k, model in models.items():
        budget = model.payload()
        times = np.stack(traces[k])
        prices.append(
            {
                "label": k,
                "bytes": budget,
                "scratch": work[k],
                "mean_us": times.mean(),
                "median_us": np.median(times),
                "p95_us": np.quantile(times, 0.95),
                "min_mean_us": times.mean(1).min(),
                "max_mean_us": times.mean(1).max(),
            }
        )
    write_rows(DIR / f"{name}-cost.csv", prices)
    save_arrays(CACHE / name / "review-time.npz", **{k: np.stack(v) for k, v in traces.items()})
    save_json(
        DIR / f"{name}-build.json", {"assets": pre, "source": digest(Path(__file__)), "core": core}
    )
    print(name, "timing complete", flush=True)


def assess_cases(name):
    verify(name)
    archive = load(DIR / f"{name}-build.json")
    for role in ROLES[name]:
        f = open_role(name, role, True)
        stored = read_events(name, role, ["packed", "sensitivity"])["ndcg"]
        extra = {}
        checks = []
        for obj in archive["assets"]:
            k = obj["model"]
            if k == "H" and role == "suffix":
                continue
            file = CACHE / name / "packed" / f"extra-review-{k}.npz"
            assert digest(file) == obj["hash"]
            model = Runtime.read(file)
            ids, _, _, _ = model.predict(f.h, max(KS))
            n, r = score_positions(ids, f, KS)
            extra[k] = n
            if k == "H":
                with np.load(folder(name, role) / "paired-support.npz") as ref:
                    expected = ref["M_plus"]
            else:
                expected = stored[
                    "joint_" + ("direct" if k.startswith("walk") else "centered") + "_with_M"
                ][:, 1]
            gap = n[:, 1] - expected
            checks.append(
                {
                    "model": k,
                    "n": len(gap),
                    "payload": model.payload(),
                    "mean": n[:, 1].mean(),
                    "recall100": r[:, 1].mean(),
                    "native": expected.mean(),
                    "gap": gap.mean(),
                    "max_gap": np.max(abs(gap)),
                    "users_different": (abs(gap) > 1e-12).sum(),
                }
            )
            assert abs(gap.mean()) < 0.00005
        dest = OUT / "assessment" / f"{name}-{role}"
        write_rows(dest / "extended-implementations.csv", checks)
        save_arrays(folder(name, role) / "replicas.npz", **extra)
        candidates = [
            "graph_walk",
            "incidence_graph_walk",
            "walk_centered_best",
            "walk_static_centered",
            "incidence_walk_static_centered",
            "walk_centered_all",
            "incidence_walk_centered_best",
            "own_tuned",
            "full",
            G,
            "prune:rows:0.25",
            "ease_centered_128",
        ]
        merged = {**stored, **extra}
        rows = []
        for k, score in extra.items():
            for rival in candidates:
                if rival not in merged:
                    continue
                for j, cut in enumerate(KS):
                    p = paired(score[:, j], merged[rival][:, j])
                    bound = paired(
                        score[:, j], merged[rival][:, j], 3 * len(candidates) * len(EXTRAS)
                    )
                    rows.append(
                        dict(
                            lhs=k,
                            rhs=rival,
                            k=cut,
                            **p,
                            lo_family=bound["lo"],
                            hi_family=bound["hi"],
                        )
                    )
        write_rows(dest / "extended-pairs.csv", rows)
        print(name, role, checks, flush=True)


def pruning():
    # Every measured arm versus F, within the three first external cohorts. Yelp is descriptive.
    tasks = [("fsq", "test"), ("fsq", "chronology"), ("bright", "test")]
    count = sum(len(load(folder(k, r) / "packed.json")["indices"]) - 1 for k, r in tasks)
    rows = []
    for name, role in [*tasks, ("yelp", "development")]:
        scores = read_events(name, role, ["packed"])["ndcg"]
        costs = {r["label"]: int(r["payload_bytes"]) for r in read(OUT / name / "models.csv")}
        for label, v in scores.items():
            if label == "full" or label not in costs:
                continue
            base = scores["full"][:, 1]
            single = paired(base, v[:, 1])
            broad = paired(base, v[:, 1], count)
            rows.append(
                dict(
                    dataset=name,
                    role=role,
                    competitor=label,
                    payload=costs[label],
                    fraction=costs[label] / costs["full"],
                    **single,
                    family=count,
                    wide_lo=broad["lo"],
                    wide_hi=broad["hi"],
                    loss_below_001=int(broad["hi"] < 0.001),
                )
            )
    write_rows(DIR / "pruning.csv", rows)
    print("Full vs all deployed alternatives. Adjustment count", count)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", choices=("time", "assess", "pruning"))
    p.add_argument("--names", nargs="+", choices=TASKS, default=TASKS)
    args = p.parse_args()
    DIR.mkdir(exist_ok=True, parents=True)
    if args.job == "pruning":
        pruning()
    else:
        for n in args.names:
            (measure if args.job == "time" else assess_cases)(n)
