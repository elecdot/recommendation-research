"""Choose the same fixed-background interventions for every information restriction."""

import argparse
import time

import numpy as np
from alternatives import build
from arms import Branch
from common import OUT, array_hash, fold_hash, load, save_json
from context import TASKS, base_data, context, development, features, training_model
from external_fit import reference_table
from metrics import sweep
from ranking import Scorer
from study import write_rows
from tables import empirical_cell_mean
from worlds import screen_model

SLOPES = (
    -16.0,
    -8.0,
    -4.0,
    -3.0,
    -2.0,
    -1.75,
    -1.5,
    -1.25,
    -1.0,
    -0.75,
    -0.5,
    -0.375,
    -0.25,
    -0.125,
    -0.0625,
    0.0,
    0.0625,
    0.125,
    0.25,
    0.375,
    0.5,
    0.75,
    1.0,
    1.25,
    1.5,
    1.75,
    2.0,
    2.5,
    3.0,
    4.0,
    6.0,
    8.0,
    16.0,
)
SHARES = (0.015625, 0.03125, 0.0625, 0.125, 0.25)


def specs(name):
    """A priori development catalog. Single-axis arms always include zero."""
    yield from ("full", "zero", "market_null", "cell", "support:mean", "support:target")
    for key in (
        "degree",
        "octave",
        "market",
        "both",
        "backoff",
        "exact",
        "random",
        "visits-64",
        "visits-256",
        "negative-256",
        "visits-64-plain",
    ):
        yield f"group:{key}"
        yield f"group:{key}:reuse"
    if name == "yelp":
        yield from ("group:impute", "group:impute:reuse", "within:impute")
    if name == "fsq":
        yield from ("group:grid", "group:grid:reuse", "group:category", "group:category:reuse")
    yield from ("within:both", "within:visits-256")
    for key in ("backoff", "visits-64"):
        for mode in (
            "strict",
            "strict_reuse",
            "nonzero_mean",
            "ordinary_gate",
            "cooc",
            "positive",
            "binary",
            "counts",
        ):
            yield f"alt:{key}:{mode}"
    for size in SHARES:
        for method in ("rows", "abs", "weighted", "wanda"):
            yield f"prune:{method}:{size}"
    for size in (0.125, 0.25):
        for mode in ("leave", "residual", "abs", "leave:initial"):
            yield f"exceptions:visits-64:{size}:{mode}"
    for r in (8, 16, 32, 64):
        yield f"rank:{r}"
        yield f"rank_mask:{r}"
    for key in (0, 32, 128, "mask"):
        yield f"two:{key}"


def make_branch(ctx, spec):
    if spec == "market_null":
        return Branch(groups=ctx.null())
    if spec == "cell":
        return Branch(groups=empirical_cell_mean(ctx.sc.negative, ctx.encoder.codes("exact")))
    return build(ctx.encoder, spec)


def grid_winner(grid, values):
    return max(range(len(grid)), key=lambda i: (values[i], -abs(grid[i]), -grid[i]))


def screen_grid(ctx, fold, branch, slopes, *, anchor=None):
    """If anchor is supplied, scan restoring the item table at a fixed projected rule."""
    parts = []
    for h, y, _, _, d, m, off in features(ctx, fold):
        value = branch.score(h)
        if anchor is None:
            base = off
            feature = value - d
        else:
            base = off + np.float32(anchor) * (value - d)
            feature = m - value
        parts.append(sweep(base, feature, slopes, y)[:, :, 0])
    return np.concatenate(parts)


def adjudicate(ctx, branch, screen, valid, anchor=None):
    grid = sorted(set(SLOPES) | ({anchor} if anchor is not None else set()))
    screen_scores = screen_grid(ctx, screen, branch, grid, anchor=anchor).mean(0)
    order = sorted(range(len(grid)), key=lambda i: (-screen_scores[i], abs(grid[i]), grid[i]))
    # Include the best challenger of each sign even if the first few points all agree.
    nominees = {0.0, 1.75, *(grid[j] for j in order[:3])}
    for sign in (-1, 1):
        nominees.add(next(grid[j] for j in order if sign * grid[j] > 0))
    if anchor is not None:
        nominees.add(anchor)
    candidates = sorted(nominees)
    valid_scores = screen_grid(ctx, valid, branch, candidates, anchor=anchor).mean(0)
    adjudicated = dict(zip(candidates, valid_scores))
    all_scores = []
    for b, s in zip(grid, screen_scores):
        v = adjudicated.get(b)
        pooled = (
            None
            if v is None
            else (s * len(screen.sample) + v * len(valid.sample))
            / (len(screen.sample) + len(valid.sample))
        )
        all_scores.append(
            {
                "b": b,
                "screen": float(s),
                "validation": None if v is None else float(v),
                "pooled": None if v is None else float(pooled),
            }
        )
    finalists = [r for r in all_scores if r["pooled"] is not None]

    def winner(pool):
        return max(pool, key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]))

    best = winner(finalists)
    positive = winner([r for r in finalists if r["b"] > 0])
    negative = winner([r for r in finalists if r["b"] < 0])
    return {
        "winner": best,
        "positive": positive,
        "negative": negative,
        "boundary": abs(best["b"]) == max(map(abs,grid)),
        "scores": all_scores,
    }


def screen_degree(name):
    x, _ = base_data(name)
    sc = Scorer(x, training_model(name))
    screen = development(name, "screen")
    d = reference_table(name, "degree")
    record, scores = screen_model(sc, screen, d, sc.scale(d))
    record.update(fold=fold_hash(screen), matrix=array_hash(d))
    write_rows(
        OUT / name / "degree-grid.csv",
        [{"a": a, "c": c, "b": b, "ndcg100": v} for (a, c, b), v in scores.items()],
    )
    save_json(OUT / name / "background.json", record)
    print("Frozen calibration anchor", record["selection"]["primary"], flush=True)


def measure(name, chosen, restore):
    ctx = context(name)
    screen = development(name, "screen")
    valid = development(name, "validation")
    if name == "yelp":
        assert not np.intersect1d(screen.sample, valid.sample).size
    folder = OUT / name / ("restore" if restore else "slopes")
    for spec in chosen:
        path = folder / (spec.replace(":", "-") + ".json")
        if path.exists():
            assert load(path)["spec"] == spec
            continue
        start = time.monotonic()
        branch = make_branch(ctx, spec)
        construction = time.monotonic() - start
        anchor = None
        if restore:
            anchor = load(OUT / name / "slopes" / path.name)["winner"]["b"]
        result = adjudicate(ctx, branch, screen, valid, anchor)
        result.update(
            spec=spec,
            background=ctx.background,
            construction_seconds=construction,
            anchor=anchor,
            folds=[fold_hash(screen), fold_hash(valid)],
        )
        save_json(path, result)
        print(
            spec,
            "slope",
            result["winner"]["b"],
            "pooled",
            round(result["winner"]["pooled"], 7),
            flush=True,
        )
        del branch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("job", choices=("degree", "slopes", "restore"))
    parser.add_argument("--specs", nargs="+")
    parser.add_argument("--range", type=int, nargs=2)
    args = parser.parse_args()
    if args.job == "degree":
        assert args.platform != "yelp"
        screen_degree(args.platform)
    else:
        selected = args.specs or list(specs(args.platform))
        if args.range:
            selected = selected[slice(*args.range)]
        measure(args.platform, selected, args.job == "restore")
