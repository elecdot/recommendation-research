"""Test information added by explicit negatives after tuning a two-pass scorer."""

import argparse

import numpy as np
from calibration import SLOPES
from common import OUT, load, save_json
from context import TASKS, context, development, features
from metrics import sweep
from pivots import Propagation


def choice(name, kind, mode, count, label="centered"):
    record = load(OUT / name / "propagation" / f"{kind}-{mode}-{count}.json")
    return {"kind": kind, "mode": mode, "count": count, **record["winners"][label]}


def best(name, kind, mode, counts, label="centered"):
    rows = [choice(name, kind, mode, t, label) for t in counts]
    return max(rows, key=lambda r: (r["pooled"], -r["count"]))


def mechanisms(name):
    return {
        "degree": best(name, "degree", "degree", (32, 128, 0)),
        "centered": choice(name, "ease", "hard", 128),
    }


def augmented(ctx, fold, winner, slopes):
    by_degree = winner["kind"] == "degree"
    count = winner["count"]
    runner = Propagation(ctx.sc.positive, ctx.sc.freq, "hard" if count else "all", count)
    all_scores = []
    for h, labels, p, _, d, m, degree_score in features(ctx, fold):
        parts = runner.run(h)
        np.testing.assert_allclose(parts.first, p, atol=1e-6, rtol=1e-6)
        base = degree_score if by_degree else p
        prior = d if by_degree else parts.prior
        final = (
            base + np.float32(winner["lambda"]) * parts.second - np.float32(winner["nu"]) * prior
        )
        all_scores.append(sweep(final, m - d, slopes, labels)[:, :, 0])
    return np.concatenate(all_scores).mean(0)


def main(name):
    ctx = context(name)
    screen = development(name, "screen")
    valid = development(name, "validation")
    for label, rule in mechanisms(name).items():
        grid = sorted(set(SLOPES) | {-128.0, -64.0, -32.0, -24.0, 24.0, 32.0, 64.0, 128.0})
        first = augmented(ctx, screen, rule, grid)
        order = sorted(range(len(grid)), key=lambda j: (-first[j], abs(grid[j]), grid[j]))
        pool = {0.0, 1.75, *(grid[j] for j in order[:3])}
        for sign in (-1, 1):
            pool.add(next(grid[j] for j in order if sign * grid[j] > 0))
        pool = sorted(pool)
        scores = dict(zip(pool, augmented(ctx, valid, rule, pool)))
        rows = []
        for b, value in zip(grid, first):
            other = scores.get(b)
            combined = (
                (value * len(screen.sample) + other * len(valid.sample))
                / (len(screen.sample) + len(valid.sample))
                if other is not None
                else None
            )
            rows.append({"b": b, "screen": float(value), "validation": other, "pooled": combined})
        eligible = [r for r in rows if r["pooled"] is not None]
        np.testing.assert_allclose(
            next(r["pooled"] for r in rows if r["b"] == 0.0), rule["pooled"], atol=2e-6, rtol=0
        )
        results = {"base": rule, "scores": rows}
        for kind, sign in (("winner", 0), ("positive", 1), ("negative", -1)):
            results[kind] = max(
                (r for r in eligible if not sign or sign * r["b"] > 0),
                key=lambda r: (r["pooled"], -abs(r["b"])),
            )
        save_json(OUT / name / "propagation" / f"restore-{label}.json", results)
        print(name, label, rule, results["winner"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    main(parser.parse_args().platform)
