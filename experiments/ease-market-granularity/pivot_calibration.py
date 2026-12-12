"""Screen pivot, popularity and positive-group alternatives using only development data."""

import argparse
from itertools import product

import numpy as np
from calibration import make_branch
from common import OUT, array_hash, fold_hash, load, save_json
from context import TASKS, context, development, features
from metrics import grid_kernel
from pivots import Propagation, configurations, get_operator
from range_rank import block, plan

LAMBDAS = (
    -4.0,
    -1.0,
    -0.25,
    0.0,
    0.125,
    0.25,
    0.5,
    0.75,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    6.0,
    8.0,
    12.0,
    16.0,
    24.0,
    32.0,
    48.0,
    64.0,
    96.0,
    128.0,
    256.0,
)
RATIOS = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0)


def plane(mode):
    points = {(a, 0.0) for a in LAMBDAS}
    points.update((0.0, v) for v in LAMBDAS)
    if mode == "single":
        return sorted(p for p in points if p[0] == 0)
    if mode == "degree":
        points.update(
            product(
                (0.25, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 32.0, 64.0, 128.0),
                (
                    -4.0,
                    -1.0,
                    0.0,
                    0.5,
                    1.0,
                    2.0,
                    4.0,
                    6.0,
                    8.0,
                    12.0,
                    16.0,
                    24.0,
                    32.0,
                    64.0,
                    128.0,
                ),
            )
        )
    else:
        points.update((a, r * a) for a in LAMBDAS if a > 0 for r in RATIOS)
    return sorted(points)


def evaluate_grid(ctx, fold, operator, mode, cap, grid, kind):
    """Model is base + λ·second − ν·prior. The 'degree' variant uses D as prior."""
    params = plan([(a, 0.0, b) for a, b in grid])
    mechanism = mode == "degree"
    actual_mode = "hard" if mechanism and cap else ("all" if mechanism else mode)
    grouped = mode == "group"
    if grouped:
        proxy = make_branch(ctx, "alt:visits-64:positive_plain").groups
        bg = make_branch(ctx, "alt:octave:positive_plain").groups
    else:
        method = Propagation(operator, ctx.sc.freq, actual_mode, cap)
    values = []
    stats = []
    if mechanism:
        iterator = ((h, y, base, d) for h, y, _, _, d, _, base in features(ctx, fold))
    else:
        iterator = (
            (
                fold.h[start : start + 32],
                fold.labels(start, min(start + 32, len(fold.sample))),
                None,
                None,
            )
            for start in range(0, len(fold.sample), 32)
        )
    offset = 0
    for h, y, base, d in iterator:
        if grouped:
            base = (h @ operator).toarray(order="C")
            second = proxy.score(h)
            reference = bg.score(h)
        else:
            parts = method.run(h, offset)
            offset += len(y)
            if not mechanism:
                base = parts.first
            second = parts.second
            reference = d if mechanism else parts.prior
            stats.append(
                np.stack([parts.visits, parts.work, parts.known, parts.mass, parts.first_mass], 1)
            )
        scored = block(grid_kernel(), params, (base, second, second, -reference, y), (100,), False)[
            0
        ]
        values.append(scored[:, :, 0])
    advisory = {}
    if stats:
        count, work, known, mass, first = np.concatenate(stats).T
        retained = np.divide(mass, first, out=np.zeros_like(mass), where=first > 0)
        advisory = {
            "mean_pivots": float(count.mean()),
            "mean_second_reads": float(work.mean()),
            "median_second_reads": float(np.median(work)),
            "mean_seen_pivots": float(known.mean()),
            "any_seen": float((known > 0).mean()),
            "mean_mass_share": float(retained.mean()),
        }
    return np.concatenate(values).mean(0), advisory


def summarize_grid(screen, valid, scores, other):
    rows = []
    for (a, b), s in scores.items():
        v = other.get((a, b))
        pooled = (
            (s * len(screen.sample) + v * len(valid.sample))
            / (len(screen.sample) + len(valid.sample))
            if v is not None
            else None
        )
        rows.append(
            {
                "lambda": a,
                "nu": b,
                "screen": float(s),
                "validation": None if v is None else float(v),
                "pooled": None if pooled is None else float(pooled),
            }
        )
    winners = {}
    for label, test in (
        ("centered", lambda a, b: True),
        ("pure", lambda a, b: b == 0.0),
        ("exact", lambda a, b: a == b),
        ("prior_only", lambda a, b: a == 0.0),
    ):
        eligible = [r for r in rows if r["pooled"] is not None and test(r["lambda"], r["nu"])]
        winners[label] = max(
            eligible, key=lambda r: (r["pooled"], -abs(r["lambda"]), -abs(r["nu"]))
        )
    return winners, rows


def choose(ctx, screen, valid, operator, kind, mode, cap):
    coarse = plane(mode)
    first, stats = evaluate_grid(ctx, screen, operator, mode, cap, coarse, kind)
    scores = dict(zip(coarse, first))

    def ordering(r):
        return (-scores[r], abs(r[0]), abs(r[1]), r)

    nominees = set()
    stages = []
    for label, test in (
        ("centered", lambda a, b: True),
        ("pure", lambda a, b: b == 0.0),
        ("exact", lambda a, b: a == b),
        ("prior_only", lambda a, b: a == 0.0),
    ):
        choices = sorted([r for r in scores if test(*r)], key=ordering)
        nominees.update(choices[:3])
        a, b = choices[0]
        steps = (max(0.125, abs(a) / 4), max(0.125, abs(b) / 4))
        extra = {
            (a + u * steps[0], b + v * steps[1])
            for u, v in product((-1.0, -0.5, 0, 0.5, 1.0), repeat=2)
            if test(a + u * steps[0], b + v * steps[1])
        }
        if mode == "single":
            extra = {r for r in extra if r[0] == 0.0}
        stages.append((label, extra))
    refined = sorted(set().union(*(x[1] for x in stages)) - set(coarse))
    if refined:
        values, _ = evaluate_grid(ctx, screen, operator, mode, cap, refined, kind)
        scores.update(zip(refined, values))
    for _, extra in stages:
        nominees.update(sorted(extra, key=ordering)[:2])
    nominees.add((0.0, 0.0))
    if kind == "ease" and mode == "hard" and cap == 128:
        nominees.add((6.0, 24.0))
    if mode == "degree":
        nominees.update((a, a) for a in (1.0, 4.0, 6.0, 8.0, 16.0))
    # All added diagnostic candidates must have been scored before nomination.
    absent = sorted(nominees - set(scores))
    if absent:
        extra_values, _ = evaluate_grid(ctx, screen, operator, mode, cap, absent, kind)
        scores.update(zip(absent, extra_values))
    top = sorted(nominees)
    other, _ = evaluate_grid(ctx, valid, operator, mode, cap, top, kind)
    winners, rows = summarize_grid(screen, valid, scores, dict(zip(top, other)))
    return {
        "operator": kind,
        "mode": mode,
        "cap": cap,
        "winners": winners,
        "scores": rows,
        "diagnostics": stats,
    }


def settings(kind):
    if kind in ("ease", "walk"):
        return list(configurations(kind))
    if kind == "degree":
        return [("degree", n) for n in (32, 128, 0)]
    if kind == "group":
        return [("group", 0)]
    raise ValueError(kind)


def run(name, kind, begin, stop):
    ctx = context(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    operator = get_operator(ctx, "walk" if kind == "walk" else "ease")
    signature = array_hash(operator.indptr, operator.indices, operator.data)
    for mode, cap in settings(kind)[begin:stop]:
        path = OUT / name / "propagation" / f"{kind}-{mode}-{cap}.json"
        if path.exists():
            assert load(path)["operator_sha256"] == signature
            continue
        result = choose(ctx, screen, valid, operator, kind, mode, cap)
        result.update(operator_sha256=signature, folds=[fold_hash(screen), fold_hash(valid)])
        save_json(path, result)
        print(
            name,
            kind,
            mode,
            cap,
            [
                (k, round(v["pooled"], 7), v["lambda"], v["nu"])
                for k, v in result["winners"].items()
                if k in ("pure", "centered")
            ],
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("kind", choices=("ease", "walk", "degree", "group"))
    parser.add_argument("--range", nargs=2, type=int, default=[0, None])
    args = parser.parse_args()
    run(args.platform, args.kind, *args.range)
