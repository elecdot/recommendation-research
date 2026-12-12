"""Whole ranker comparisons, trained and nominated without assessment data."""

import argparse
from itertools import product

import numpy as np
from common import CACHE, OUT, digest, save_json
from context import TASKS, base_data, development, training_model
from external_fit import RIDGES
from graph import metrics as graph_metric
from graph import restricted, walk
from metrics import grid_kernel
from nonnegative import solve
from range_rank import block, plan
from ranking import Scorer
from scipy import sparse
from study import write_rows

OFFSET = (
    -8,
    -6,
    -5.25,
    -4.5,
    -4.25,
    -4,
    -3.75,
    -3.5,
    -3,
    -2.5,
    -2,
    -1.5,
    -1,
    -0.75,
    -0.5,
    -0.25,
    0,
    0.25,
    0.5,
    1,
    2,
    4,
    8,
)
GAIN = (
    -8,
    -4,
    -2,
    -1.5,
    -1,
    -0.75,
    -0.5,
    -0.25,
    0,
    0.25,
    0.375,
    0.5,
    0.75,
    1,
    1.25,
    1.5,
    1.75,
    2,
    2.5,
    3,
    4,
    6,
    8,
)
ALPHA = (0, 0.25, 0.3125, 0.375, 0.4375, 0.5, 0.5625, 0.625, 0.6875, 0.75, 1.0)
BETA = (0, 0.03125, 0.0625, 0.09375, 0.125, 0.1875, 0.25, 0.5, 0.75, 1.0)


def score_graph(fold, graph):
    return float(graph_metric(fold, graph, None, [100])[:, 0, 0].mean())


def graph_bank(x, info):
    if info["family"] == "nnridge":
        return solve(x, (x.T @ x).tocsr(), info["ridge"])[0]
    return restricted(walk(x, info["alpha"]), x.getnnz(axis=0), info["penalty"], info["limit"])


def nominees(rows, key="screen", n=3):
    return sorted(rows, key=lambda r: -r[key])[:n]


def adjudicate_graphs(x, screen, valid, pool, dest):
    winners = {}
    for family in ("walk", "compact_walk", "nnridge"):
        candidates = nominees(
            [r for r in pool if r["family"] == family], n=5 if family == "walk" else 3
        )
        for r in candidates:
            graph = graph_bank(x, r)
            held = score_graph(valid, graph)
            r["validation"] = held
            r["pooled"] = (held * len(valid.sample) + r["screen"] * len(screen.sample)) / (
                len(valid.sample) + len(screen.sample)
            )
        chosen = nominees(candidates, "pooled", 1)[0]
        winner = graph_bank(x, chosen)
        path = dest / f"{family}.npz"
        sparse.save_npz(path, winner)
        winners[family] = chosen | {"sha256": digest(path)}
    return winners


def graphs(name):
    x, _ = base_data(name)
    screen = development(name, "screen")
    valid = development(name, "validation")
    path = CACHE / name / "whole"
    path.mkdir(exist_ok=True, parents=True)
    rows = []
    for a in ALPHA:
        matrix = walk(x, a)
        for b in BETA:
            g = restricted(matrix, x.getnnz(axis=0), b, 0)
            rows.append(
                {
                    "family": "walk",
                    "alpha": a,
                    "penalty": b,
                    "limit": 0,
                    "ridge": "",
                    "screen": score_graph(screen, g),
                    "nnz": g.nnz,
                    "error": "",
                    "validation": "",
                    "pooled": "",
                }
            )
        print(name, "direct", a, max(r["screen"] for r in rows), flush=True)
    for r in nominees(rows, n=4):
        for limit in (32, 100, 256):
            spec = r | {"family": "compact_walk", "limit": limit}
            g = graph_bank(x, spec)
            spec.update(screen=score_graph(screen, g), nnz=g.nnz)
            rows.append(spec)
    gram = (x.T @ x).tocsr()
    for ridge in (8, 32, 128, 256, 512, 2048):
        g, error, _ = solve(x, gram, ridge)
        rows.append(
            {
                "family": "nnridge",
                "alpha": "",
                "penalty": "",
                "limit": 0,
                "ridge": ridge,
                "screen": score_graph(screen, g),
                "nnz": g.nnz,
                "error": error,
                "validation": "",
                "pooled": "",
            }
        )
        print(name, "positive fit", ridge, rows[-1]["screen"], flush=True)
    choices = adjudicate_graphs(x, screen, valid, rows, path)
    write_rows(OUT / name / "whole-graphs.csv", rows)
    save_json(OUT / name / "chosen-graphs.json", choices)


def score_affine(sc, fold, feature, params):
    """Screen p + a e + b X by the common exact top-K kernel."""
    match = plan([(a, 0.0, b) for a, b in params])
    values = []
    for start in range(0, len(fold.sample), 32):
        stop = min(len(fold.sample), start + 32)
        h = fold.h[start:stop]
        p = (h @ sc.positive).toarray(order="C")
        e = np.ascontiguousarray((h[:, sc.warm] @ sc.octave_hist.T).toarray() @ sc.mean)
        m = (h @ sc.negative).toarray(order="C") if feature is None else feature.score(h)
        y = fold.labels(start, stop)
        outcomes = block(grid_kernel(), match, (p, e, e, m, y), (100,), False)[0]
        values.append(outcomes[:, :, 0])
    return np.concatenate(values).mean(0)


def affine_candidates(sc, screen, valid, feature=None):
    params = list(product(OFFSET, GAIN))
    base = score_affine(sc, screen, feature, params)
    scores = dict(zip(params, base))
    winner = max(scores, key=lambda r: (scores[r], -abs(r[1]), -abs(r[0])))
    offsets = [max(0.25, abs(u) / 4) for u in winner]
    refined = sorted(
        {
            (winner[0] + s * offsets[0], winner[1] + t * offsets[1])
            for s, t in product((-1.0, -0.5, 0, 0.5, 1.0), repeat=2)
        }
        - set(params)
    )
    scores.update(dict(zip(refined, score_affine(sc, screen, feature, refined))))
    finalists = sorted(scores, key=lambda r: (-scores[r], abs(r[1]), abs(r[0])))[:5]
    finalists = list(dict.fromkeys(finalists + [(0, -1), (0, 0), (0, 1)]))
    val = dict(zip(finalists, score_affine(sc, valid, feature, finalists)))
    rows = []
    for (a, b), s in scores.items():
        held = val.get((a, b))
        pooled = (
            (s * len(screen.sample) + held * len(valid.sample))
            / (len(screen.sample) + len(valid.sample))
            if held is not None
            else ""
        )
        rows.append(
            {
                "a": a,
                "b": b,
                "screen": s,
                "validation": held if held is not None else "",
                "pooled": pooled,
            }
        )
    return rows


def ease(name):
    screen, valid = development(name, "screen"), development(name, "validation")
    all_rows = []
    for ridge in RIDGES:
        path = OUT / name / "ease" / f"ridge-{ridge}.csv"
        if not path.exists():
            x, _ = base_data(name)
            sc = Scorer(x, training_model(name, ridge))
            rows = affine_candidates(sc, screen, valid)
            write_rows(path, rows)
            del sc
        from common import read

        selected = [r for r in read(path) if r["pooled"] != ""]
        all_rows.extend(
            {"ridge": ridge, **{k: float(v) for k, v in row.items()}} for row in selected
        )
        print(name, "ridge", ridge, max(float(r["pooled"]) for r in selected), flush=True)
    winners = {}
    for family, b in (("signed", -1), ("positive", 0), ("absolute", 1), ("tuned", None)):
        choices = [r for r in all_rows if b is None or (r["a"] == 0 and r["b"] == b)]
        winners[family] = nominees(choices, "pooled", 1)[0]
    save_json(OUT / name / "chosen-ease.json", winners)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("job", choices=("graphs", "ease"))
    args = parser.parse_args()
    (graphs if args.job == "graphs" else ease)(args.platform)
