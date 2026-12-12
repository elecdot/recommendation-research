"""Pre-assessment checks and selection for the conditional-mean broadcast hypothesis."""

import argparse
from itertools import product

import numpy as np
from arms import Branch
from calibration import SLOPES, adjudicate, make_branch
from common import OUT, load, save_json
from compact import prune_negative
from context import TASKS, context, development, features
from external_fit import reference_table
from metrics import grid_kernel
from range_rank import block, plan
from tables import GroupTable, item_classes

G = "alt:visits-64:nonzero_mean"
PLAIN = "group:visits-64"
CORRECTED = "group:visits-64:reuse"
CITY = "group:backoff"
RESTORE = (G, PLAIN, CORRECTED, CITY, "market_null", "group:exact", "group:both:reuse")
MODES = ("positive_ratio", "density_ratio", "positive_plain", "density_plain", "strict_broadcast")


def artifact(spec):
    return spec.replace(":", "-") + ".json"


def selected_slope(name, spec):
    return load(OUT / name / "slopes" / artifact(spec))["winner"]["b"]


def extra_specs(name):
    options = [f"alt:visits-64:{mode}" for mode in MODES]
    options.extend(
        f"alt:{group}:nonzero_mean"
        for group in ("visits-256", "negative-256", "random", "market", "octave")
    )
    options.extend(
        [
            "matched:abs",
            "matched:rows",
            "matched:wanda",
            "matched:weighted",
            "matched:rank",
            "matched:rank_mask",
        ]
    )
    if name != "yelp" and (OUT / name / "extra.json").is_file():
        options.append("extra")
    return options


def cost_proxy(branch):
    matrix = branch.groups.table
    return int(matrix.nnz * 6 + matrix.indptr.nbytes + len(branch.groups.codes) * 2)


def make(ctx, spec, budget):
    if spec == "extra":
        return Branch(
            groups=GroupTable(
                item_classes(ctx.sc.freq, ctx.market)[0], reference_table(ctx.name, "extra"), True
            )
        )
    if spec.startswith("matched:"):
        kind = spec.split(":")[1]
        if kind in ("rank", "rank_mask"):
            r = max(1, min(len(ctx.sc.freq), budget // (8 * len(ctx.sc.freq))))
            return make_branch(ctx, f"{kind}:{r}")
        keep = min(ctx.sc.negative.nnz, budget // 6)
        return Branch(explicit=prune_negative(ctx.sc, kind, keep))
    return make_branch(ctx, spec)


def two_coefficients(ctx, fold, feature, params, standalone=False):
    """Match a shared mean and a second coefficient applied only on positive-support entries."""
    grid = plan([(b, 0.0, t) for b, t in params])
    scores = []
    for h, labels, p, e, d, m, off in features(ctx, fold):
        mu = feature.groups.score(h)
        corr = (h @ feature.explicit).toarray()
        base = p if standalone else off
        increment = mu if standalone else mu - d
        out = block(grid_kernel(), grid, (base, increment, increment, corr, labels), (100,), False)[
            0
        ]
        scores.append(out[:, :, 0])
    return np.concatenate(scores).mean(0)


def free_gate(ctx, screen, valid, spec, standalone):
    if spec == G:
        feature = make_branch(ctx, CORRECTED)
    else:
        # Build positive-only broadcasts and separately gate their positive positions.
        from tables import subtract_at_support

        feature = make_branch(ctx, spec)
        feature.explicit = -subtract_at_support(feature.groups, ctx.sc.positive)
    coarse = (
        -8.0,
        -4.0,
        -2.0,
        -1.0,
        -0.5,
        -0.25,
        0.0,
        0.25,
        0.5,
        1.0,
        1.25,
        1.5,
        1.75,
        2.0,
        3.0,
        4.0,
        8.0,
    )
    grid = sorted(set(product(coarse, coarse)) | {(b, v) for b in SLOPES for v in (0.0, b)})
    scores = two_coefficients(ctx, screen, feature, grid, standalone)

    def tie(i):
        b, t = grid[i]
        return (-scores[i], abs(t), abs(b), t, b)

    ids = sorted(range(len(grid)), key=tie)[:5]
    for chosen in (lambda b, t: b == 0.0, lambda b, t: t == 0.0, lambda b, t: b == t):
        ids.append(min((i for i, p in enumerate(grid) if chosen(*p)), key=tie))
    nominations = list(dict.fromkeys([grid[i] for i in ids] + [(0.0, 0.0)]))
    validation = dict(
        zip(nominations, two_coefficients(ctx, valid, feature, nominations, standalone))
    )
    rows = []
    for (b, t), s in zip(grid, scores):
        v = validation.get((b, t))
        pooled = (
            None
            if v is None
            else (s * len(screen.sample) + v * len(valid.sample))
            / (len(screen.sample) + len(valid.sample))
        )
        rows.append(
            {
                "b": b,
                "correction": t,
                "screen": float(s),
                "validation": None if v is None else float(v),
                "pooled": None if v is None else float(pooled),
            }
        )
    finalists = [r for r in rows if r["pooled"] is not None]
    best = max(finalists, key=lambda r: (r["pooled"], -abs(r["correction"]), -abs(r["b"])))
    return {"spec": spec, "only_positive": standalone, "best": best, "scores": rows}


def main(name, job):
    ctx = context(name)
    base = OUT / name
    screen, valid = development(name, "screen"), development(name, "validation")
    budget = cost_proxy(make_branch(ctx, G))
    if job == "gates":
        for label, spec, no_prior in (
            ("free", G, False),
            ("no_prior", G, True),
            ("positive", "alt:visits-64:positive_plain", True),
            ("positive_density", "alt:visits-64:density_plain", True),
        ):
            path = base / "gates" / (label + ".json")
            if not path.exists():
                result = free_gate(ctx, screen, valid, spec, no_prior)
                save_json(path, result)
                print(label, result["best"], flush=True)
        return
    choices = RESTORE if job == "restore" else extra_specs(name)
    for spec in choices:
        folder = "restore" if job == "restore" else "slopes"
        path = base / folder / artifact(spec)
        if path.exists():
            continue
        branch = make(ctx, spec, budget)
        anchor = selected_slope(name, spec) if job == "restore" else None
        result = adjudicate(ctx, branch, screen, valid, anchor)
        result.update(spec=spec, background=ctx.background, anchor=anchor, matched_bytes=budget)
        save_json(path, result)
        print(spec, result["winner"], flush=True)
        del branch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("job", choices=("gates", "extra", "restore"))
    args = parser.parse_args()
    main(args.platform, args.job)
