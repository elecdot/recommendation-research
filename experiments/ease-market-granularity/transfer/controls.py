"""New users, old optimizers: tune identical walks, EASE and conditional replacements."""

import argparse
from collections import defaultdict
from types import SimpleNamespace

import numpy as np
from banks import bank, context
from geo import bundle
from population import RESULT, WORK
from split import profiles, training

# isort: split
from arms import Branch
from common import KS, array_hash, load, save_json
from context import features
from joint_support import flat
from metrics import rank, sweep
from pivot_calibration import choose
from pivots import STATIC_VALUES, T_VALUES, Propagation
from ranking import Scorer
from serving import pack_linear, pack_propagation
from stress import LEVELS, nominate
from study import write_rows
from supplement import CORRECTED, G, make

PRUNING = tuple(f"prune:{method}:{share}" for method in ("rows", "abs") for share in (0.25, 0.125))


def pivot_grid(label):
    assert not (WORK / "test-y.npz").exists()
    x = training()[0]
    sc = Scorer(x, bank(256))
    ctx = SimpleNamespace(sc=sc)
    op = bundle().w if label == "walk" else sc.positive
    tag = array_hash(op.indptr, op.indices, op.data)
    screen, valid = profiles("screen"), profiles("validation")
    rows = []
    sets = (
        [("hard", k) for k in T_VALUES]
        + [("static", k) for k in STATIC_VALUES]
        + [("all", 0), ("single", 0)]
    )
    for mode, t in sets:
        file = RESULT / "pivots" / f"{label}-{mode}-{t}.json"
        if not file.exists():
            result = choose(ctx, screen, valid, op, label, mode, t)
            save_json(file, {"table": tag, **result})
        r = load(file)
        assert r["table"] == tag
        for family in ("pure", "centered"):
            best = r["winners"][family]
            rows.append(dict(kind=label, mode=mode, count=t, family=family, **best))
        print(label, mode, t, round(rows[-1]["pooled"], 7), flush=True)
    choices = {}
    for mode in ("hard", "static", "all", "single"):
        for family in ("centered", "pure"):
            eligible = [r for r in rows if r["mode"] == mode and r["family"] == family]
            choices[label + "_" + mode + "_" + family] = max(
                eligible, key=lambda x: (x["pooled"], -x["count"])
            )
    write_rows(RESULT / f"{label}-paths.csv", rows)
    save_json(RESULT / f"{label}-paths.json", choices)


def main_grid():
    assert not (WORK / "test-y.npz").exists()
    ctx = context()
    screen, valid = profiles("screen"), profiles("validation")
    result = {}
    for key in ("full", G, *PRUNING):
        term = make(ctx, key, None)

        def values(fold, params, branch=term):
            rows = []
            for h, y, _, _, d, m, off in features(ctx, fold):
                rows.append(sweep(off, branch.score(h) - d, params, y)[:, :, 0])
            return np.concatenate(rows).mean(0)

        first = values(screen, LEVELS)
        candidate = sorted(set(nominate(LEVELS, first)) | {1.0})
        other = dict(zip(candidate, values(valid, candidate)))
        grid = []
        for a, v in zip(LEVELS, first):
            u = other.get(a)
            grid.append(
                {
                    "b": a,
                    "screen": v,
                    "validation": u,
                    "pooled": 0.5 * (v + u) if u is not None else None,
                }
            )
        best = max(
            (r for r in grid if r["pooled"] is not None),
            key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]),
        )
        result[key] = {"winner": best, "grid": grid}
        print(key, best, flush=True)
    codes = ctx.encoder.codes("visits-64")
    _, info = flat(ctx.sc, codes)
    save_json(
        RESULT / "conditional.json", {"choices": result, "code": array_hash(codes), "support": info}
    )


def terms(ctx, fold):
    decision = load(RESULT / "conditional.json")
    chosen = decision["choices"]
    b = np.float32(chosen["full"]["winner"]["b"])
    g = np.float32(chosen[G]["winner"]["b"])
    groups = ctx.encoder.codes("visits-64")
    assert array_hash(groups) == decision["code"]
    same = flat(ctx.sc, groups)[0]
    loc = make(ctx, "alt:backoff:nonzero_mean", None)
    projection = make(ctx, CORRECTED, None)
    compressed = {key: make(ctx, key, None) for key in PRUNING}
    for h, y, p, e, d, m, base in features(ctx, fold):
        z = projection.groups.score(h)
        k = -(h @ projection.explicit).toarray()
        values = {
            "B": base,
            "F": base + b * (m - d),
            "G": base + g * (z - d),
            "P": p,
            "S": base + b * ((h @ same).toarray() - d),
            "C": base + b * (z - k - d),
            "common_G": base + b * (z - d),
            "H": base + b * (m + k - d),
            "geographic": base + b * (loc.score(h) - d),
        }
        np.testing.assert_allclose(
            values["H"] - values["F"], values["common_G"] - values["C"], rtol=0, atol=2.0e-6
        )
        for key, est in compressed.items():
            values[key] = base + np.float32(chosen[key]["winner"]["b"]) * (est.score(h) - d)
        yield h, y, values


def scores(ctx, b, fold):
    """Return the independent analytical readout with the common full-catalog rules."""
    events = defaultdict(list)
    for _, labels, row in terms(ctx, fold):
        for k, v in row.items():
            events[k].append(rank(v, labels, KS))
    aff = load(RESULT / "ease.json")
    for r in sorted({t["ridge"] for t in aff.values()}):
        sc = Scorer(ctx.encoder.x, bank(r))
        for i in range(0, len(fold.sample), 32):
            end = min(len(fold.sample), i + 32)
            h = fold.h[i:end]
            y = fold.labels(i, end)
            p = (h @ sc.positive).toarray()
            m = (h @ sc.negative).toarray()
            e = (h[:, sc.warm] @ sc.octave_hist.T).toarray() @ sc.mean
            for label, t in aff.items():
                if r != t["ridge"]:
                    continue
                value = p + np.float32(t["a"]) * e + np.float32(t["b"]) * m
                events["own_" + label].append(rank(value, y, KS))
        del sc
    for k, op in (("walk", b.w), ("ease", ctx.sc.positive)):
        for label, config in load(RESULT / f"{k}-paths.json").items():
            method = Propagation(op, ctx.sc.freq, config["mode"], config["count"])
            for i in range(0, len(fold.sample), 32):
                end = min(len(fold.sample), i + 32)
                h = fold.h[i:end]
                y = fold.labels(i, end)
                parts = method.run(h)
                value = (
                    parts.first
                    + np.float32(config["lambda"]) * parts.second
                    - np.float32(config["nu"]) * parts.prior
                )
                events[label].append(rank(value, y, KS))
    return {k: np.concatenate(v) for k, v in events.items()}


def packed(ctx, b, key):
    sc = ctx.sc
    if key == "own_tuned":
        model = load(RESULT / "ease.json")["tuned"]
        sc = Scorer(ctx.encoder.x, bank(model["ridge"]))
        return pack_linear(
            sc, None, model["a"], 0.0, model["b"], Branch(explicit=sc.negative), "full"
        )
    if key in ("G", "F", *PRUNING):
        spec = G if key == "G" else ("full" if key == "F" else key)
        weight = load(RESULT / "conditional.json")["choices"][spec]["winner"]["b"]
        a, c = ctx.background
        return pack_linear(sc, ctx.degree, a, c - weight, weight, make(ctx, spec, None), spec)
    method = key.split("_")[0]
    w = b.w if method == "walk" else sc.positive
    r = load(RESULT / f"{method}-paths.json")[key]
    return pack_propagation(w, sc.freq, r["mode"], r["count"], r["lambda"], r["nu"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jobs", nargs="+", choices=("walk", "ease", "conditional"))
    for item in p.parse_args().jobs:
        if item == "conditional":
            main_grid()
        else:
            pivot_grid(item)
