"""Additional offline competitors, with independent calibration of negative magnitudes."""

import argparse
from collections import defaultdict

import numpy as np
from calibration import SLOPES
from common import CACHE, KS, OUT, digest, fold_hash, load, save_json
from context import TASKS, context, development, features
from mechanism_paths import expansion, normalized_direct
from metrics import rank, sweep
from operating import propagation_rules, selected
from pivots import Propagation, get_operator
from scipy import sparse
from study import write_rows
from supplement import G, make

FINITE = ("UP", "P-U+UP", "P-U+UB", "first", "fit")
FAMILIES = ("broadcast", "baseline", "degree", "centered", "direct")
LEVELS = sorted(
    set(SLOPES) | {s * b for s in (-1, 1) for b in (12.0, 20.0, 24.0, 32.0, 64.0, 128.0)}
)


def finite_inputs(ctx, fold):
    u = normalized_direct(ctx)
    meta = load(OUT / ctx.name / "recovery.json")
    stored = []
    for label in ("first", "fit"):
        path = CACHE / ctx.name / f"nnls-{label}.npz"
        assert digest(path) == meta[label]["sha256"]
        stored.append(sparse.load_npz(path))
    for h, y, p, _, d, m, off in features(ctx, fold):
        gap, up, neg, _ = expansion(ctx.sc, u, h, p, m)
        arrays = (up, gap + up, gap + up + neg, *[(h @ w).toarray(order="C") for w in stored])
        yield y, off, d, arrays


def nominate(grid, scores):
    level = sorted(zip(grid, scores), key=lambda k: (-k[1], abs(k[0]), k[0]))
    selected = {0.0, 1.75, *(l[0] for l in level[:3])}
    for sign in (-1, 1):
        selected.add(next(b for b, v in level if b * sign > 0))
    return sorted(selected)


def slope_check(ctx, screen, valid):
    def run(fold, params):
        rows = defaultdict(list)
        for y, base, d, arrays in finite_inputs(ctx, fold):
            for key, table in zip(FINITE, arrays):
                rows[key].append(sweep(base, table - d, params[key], y)[:, :, 0])
        return {k: np.concatenate(v).mean(0) for k, v in rows.items()}

    a = run(screen, dict.fromkeys(FINITE, LEVELS))
    subset = {k: nominate(LEVELS, v) for k, v in a.items()}
    v = run(valid, subset)
    n, m = len(screen.sample), len(valid.sample)
    records = {}
    for key in FINITE:
        valid_values = dict(zip(subset[key], v[key]))
        rows = []
        for b, s in zip(LEVELS, a[key]):
            t = valid_values.get(b)
            rows.append(
                {
                    "b": b,
                    "screen": s,
                    "validation": t,
                    "pooled": (s * n + t * m) / (n + m) if t is not None else None,
                }
            )
        candidates = [r for r in rows if r["pooled"] is not None]
        win = max(candidates, key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]))
        records[key] = {"winner": win, "scores": rows}
    return records


def initial(ctx, kind):
    a, c = ctx.background
    b = selected(ctx.name, "full")
    r = propagation_rules(ctx.name)
    if kind == "broadcast":
        return [(selected(ctx.name, G), 0.0), (0.0, 0.0)], [(0.0, b)]
    if kind == "baseline":
        return [(a, c, 0.0), (0.0, 0.0, 0.0)], [(a, c - b, b)]
    if kind == "degree":
        rule = r["degree_best"]
        return [(rule["lambda"], a, c - rule["nu"], 0.0), (0.0, a, c, 0.0)], [(0.0, a, c - b, b)]
    rule = r["ease_centered_128" if kind == "centered" else "walk_centered_best"]
    return [(rule["lambda"], -rule["nu"], 0.0), (0.0, 0.0, 0.0)], []


def plane_inputs(ctx, fold, kind):
    if kind == "broadcast":
        group = make(ctx, G, None)
    if kind in ("degree", "centered", "direct"):
        key = {
            "degree": "degree_best",
            "centered": "ease_centered_128",
            "direct": "walk_centered_best",
        }[kind]
        rule = propagation_rules(ctx.name)[key]
        op = get_operator(ctx, "walk" if kind == "direct" else "ease")
        depth = rule["count"]
        method = Propagation(op, ctx.sc.freq, "hard" if depth else "all", depth)
    for h, y, p, e, d, m, base in features(ctx, fold):
        if kind == "broadcast":
            yield y, base, (group.score(h) - d, m - d)
        elif kind == "baseline":
            yield y, p, (e, d, m)
        else:
            parts = method.run(h)
            if kind == "degree":
                yield y, p, (parts.second, e, d, m)
            else:
                yield y, parts.first, (parts.second, parts.prior, m)


def rule(base, axes, params):
    assert len(axes) == len(params)
    score = base
    for z, g in zip(axes, params):
        if g:
            score = score + np.float32(g) * z
    return score


def optimize(ctx, screen, valid, kind):
    seed, extra = initial(ctx, kind)
    screen_rows = list(plane_inputs(ctx, screen, kind))
    cache = {}

    def exact(pool):
        for p in pool:
            if p not in cache:
                scores = [rank(rule(b, f, p), y, (100,))[:, 0] for y, b, f in screen_rows]
                cache[p] = np.concatenate(scores).mean()

    def preference(p):
        return (-cache[p], sum(map(abs, p)), p)

    def line(p, idx, local):
        # The coordinate being changed is accumulated last only during the line search.
        current = p[idx]
        other = list(p)
        other[idx] = 0.0
        values = {current, 0.0}
        if local:
            width = max(0.125, abs(current) / 4)
            values.update(current + t * width for t in (-2, -1, -0.5, 0.5, 1, 2))
        else:
            values.update(LEVELS)
        levels = sorted(values)
        vals = []
        for y, base, axes in screen_rows:
            off = rule(base, axes, other)
            vals.append(sweep(off, axes[idx], levels, y)[:, :, 0])
        means = np.concatenate(vals).mean(0)
        points = [p[:idx] + (v,) + p[idx + 1 :] for v in levels]
        for q, z in zip(points, means):
            cache.setdefault(q, z)
        return min(points, key=preference)

    dimension = len(seed[0])
    order = list(range(dimension - 1))
    exact(seed + extra)
    first = min(seed, key=preference)
    for local in (False, True):
        for i in order:
            first = line(first, i, local)
    pure = {p for p in cache if p[-1] == 0.0}
    others = sorted(pure, key=preference)[:5]
    second = min([*seed, *extra, *others], key=preference)
    for local in (False, True):
        for i in [dimension - 1, *order, dimension - 1]:
            second = line(second, i, local)
    pure = sorted([p for p in cache if p[-1] == 0], key=preference)
    chosen = set(pure[:5] + seed)
    available = set(sorted(cache, key=preference)[:5] + extra) | chosen
    if not any(p[-1] for p in available):
        available.add(min((p for p in cache if p[-1]), key=preference))
    # Re-score all held finalists in canonical order before adjudication.
    for p in available:
        del cache[p]
    exact(available)
    screen_rows.clear()
    validation = defaultdict(list)
    for y, base, f in plane_inputs(ctx, valid, kind):
        for p in available:
            validation[p].append(rank(rule(base, f, p), y, (100,))[:, 0])
    n, m = len(screen.sample), len(valid.sample)
    finalists = []
    for p in sorted(available):
        other = np.concatenate(validation[p]).mean()
        pooled = (cache[p] * n + other * m) / (n + m)
        finalists.append(
            {
                "params": p,
                "screen": cache[p],
                "validation": other,
                "pooled": pooled,
                "no_extra": p in chosen,
            }
        )
    best = lambda group: max(group, key=lambda q: (q["pooled"], -sum(map(abs, q["params"]))))
    small = best(r for r in finalists if r["no_extra"])
    large = best(finalists)
    nonzero = best(r for r in finalists if r["params"][-1])
    rows = [{"params": k, "screen": v} for k, v in sorted(cache.items())]
    return {
        "without": small,
        "with_M": large,
        "nonzero": nonzero,
        "finalists": finalists,
        "scores": rows,
    }


def train(name):
    ctx = context(name)
    screen, valid = [development(name, k) for k in ("screen", "validation")]
    signature = [fold_hash(screen), fold_hash(valid)]
    data = OUT / name / "stress"
    path = data / "finite.json"
    if not path.exists():
        save_json(path, {"folds": signature, "choices": slope_check(ctx, screen, valid)})
    rows = []
    for label, r in load(path)["choices"].items():
        print(name, label, r["winner"], flush=True)
        rows.append(
            dict(
                arm=label,
                role="single",
                params=r["winner"]["b"],
                **{k: r["winner"][k] for k in ("screen", "validation", "pooled")},
            )
        )
    for label in FAMILIES:
        path = data / f"{label}.json"
        if not path.exists():
            save_json(path, dict(folds=signature, **optimize(ctx, screen, valid, label)))
        spec = load(path)
        for k in ("without", "with_M", "nonzero"):
            r = spec[k]
            rows.append(
                {
                    "arm": label,
                    "role": k,
                    "params": r["params"],
                    "screen": r["screen"],
                    "validation": r["validation"],
                    "pooled": r["pooled"],
                }
            )
        print(name, label, [(r["params"], r["pooled"]) for r in rows[-3:]], flush=True)
    write_rows(OUT / name / "stress.csv", rows)


def assessment(ctx, fold):
    folder = OUT / ctx.name / "stress"
    data = defaultdict(list)
    choices = load(folder / "finite.json")["choices"]
    b = selected(ctx.name, "full")
    for y, base, d, values in finite_inputs(ctx, fold):
        for key, v in zip(FINITE, values):
            for suffix, t in (("tuned", choices[key]["winner"]["b"]), ("fixed", b)):
                data[f"finite_{key}_{suffix}"].append(rank(base + np.float32(t) * (v - d), y, KS))
    for kind in FAMILIES:
        r = load(folder / f"{kind}.json")
        for y, base, f in plane_inputs(ctx, fold, kind):
            for label in ("without", "with_M", "nonzero"):
                data[f"joint_{kind}_{label}"].append(rank(rule(base, f, r[label]["params"]), y, KS))
    return {k: np.concatenate(v) for k, v in data.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", choices=TASKS)
    for name in parser.parse_args().names:
        train(name)
