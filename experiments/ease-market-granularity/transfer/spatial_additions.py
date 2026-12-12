"""Fixed spatial mixture plus one feature at a time. See spatial-extension.md."""

import argparse
from collections import defaultdict
from types import SimpleNamespace

import numpy as np
from assess import deployed, locked
from population import RESULT, WORK

# isort: split

from banks import context as new_context
from common import CACHE, OUT, digest, load, save_arrays, save_json
from context import context, development, features
from geo import bundle, rms
from joint_support import flat
from metrics import paired, rank, sweep
from pivots import Propagation
from sealed import open_role, verify
from spatial_check import Distance, dataset
from split import profiles
from study import write_rows
from supplement import CORRECTED, make

ARMS = ("M", "binary", "S", "C", "G", "M-D", "P", "W", "W4")
TICKS = sorted({0.0} | {sign * 2.0**j for sign in (-1.0, 1.0) for j in range(-12, 5)})
PAIRS = (
    [(a, "Z") for a in ARMS]
    + [("M", a) for a in ARMS if a != "M"]
    + [("nonzero_M", "Z"), ("fixed_S", "M"), ("fixed_C", "fixed_S"), ("fixed_G", "fixed_C")]
)
assert len(PAIRS) == 21
ROLES = {"transfer": ("test",), "bright": ("test",), "fsq": ("test", "chronology")}


def inputs(name):
    if name == "transfer":
        locked()
        geo = bundle()
        ctx = new_context()
        op = deployed("mix_distance")
        spec = RESULT / "mixture-distance.json"
    else:
        verify(name)
        geo = dataset(name)
        ctx = context(name)
        spec = OUT / "posthoc" / f"{name}-spatial.json"
        op = Distance(geo, load(spec), "distance_mixture")
    smooth, summary = flat(ctx.sc, ctx.encoder.codes("visits-64"))
    table = make(ctx, CORRECTED, None)
    return SimpleNamespace(
        name=name,
        ctx=ctx,
        op=op,
        static=Propagation(geo.w, ctx.sc.freq, "static", 4),
        binary=ctx.sc.negative.sign(),
        smooth=smooth,
        table=table,
        spec=digest(spec),
        info=summary,
    )


def cohort(name, role):
    if role not in (*ROLES[name], "screen", "validation"):
        raise ValueError(role)
    if name == "transfer":
        return profiles(role)
    return (
        development(name, role) if role in ("screen", "validation") else open_role(name, role, True)
    )


def blocks(b, fold):
    for h, y, p, _, d, m, _ in features(b.ctx, fold):
        _ids, _, _, z = b.op.predict(h, 100, True)
        np.testing.assert_array_equal(np.isneginf(z), y == -2)
        z[y == -2] = 0.0
        w = b.static.run(h)
        values = {
            "M": m,
            "binary": (h @ b.binary).toarray(),
            "S": (h @ b.smooth).toarray(),
            "C": b.table.score(h),
            "G": b.table.groups.score(h),
            "M-D": m - d,
            "P": p,
            "W": w.first,
            "W4": w.second - w.prior,
        }
        assert tuple(values) == ARMS and all(a.dtype == np.float32 for a in values.values())
        yield z, values, y


def weight_scale(b, fold):
    combined = defaultdict(float)
    n = 0
    for base, values, y in blocks(b, fold):
        n += len(y)
        for name, a in dict(Z=base, **values).items():
            combined[name] += rms(a, y) * len(y)
    assert n == len(fold.sample) and min(combined.values()) > 0
    return {name: float(np.sqrt(combined["Z"] / combined[name])) for name in ARMS}


def search(b, fold, scales, ticks):
    results = defaultdict(list)
    for base, values, labels in blocks(b, fold):
        ref = rank(base, labels, (100,))[:, 0]
        for name, a in values.items():
            grid = [v * scales[name] for v in ticks[name]]
            scores = sweep(base, a, grid, labels)[:, :, 0]
            np.testing.assert_array_equal(scores[:, grid.index(0.0)], ref)
            results[name].append(scores)
    return {k: dict(zip(ticks[k], np.concatenate(rows).mean(0))) for k, rows in results.items()}


def preference(scores, x):
    return (-scores[x], abs(x), x)


def fit(b):
    name = b.name
    first, second = (cohort(name, r) for r in ("screen", "validation"))
    n, m = len(first.sample), len(second.sample)
    scales = weight_scale(b, first)
    raw = search(b, first, scales, dict.fromkeys(ARMS, TICKS))
    short = {}
    for k, values in raw.items():
        ordered = sorted(TICKS, key=lambda x: preference(values, x))
        short[k] = sorted(
            {
                *ordered[:5],
                0.0,
                next(x for x in ordered if x > 0),
                next(x for x in ordered if x < 0),
            }
        )
    extra = search(b, second, scales, short)
    nominations = {}
    rows = []
    for k in ARMS:
        pooled = {x: (n * raw[k][x] + m * extra[k][x]) / (n + m) for x in short[k]}
        order = sorted(pooled, key=lambda x: preference(pooled, x))
        best = order[0]
        nominations[k] = {
            "multiplier": scales[k],
            "tick": best,
            "slope": best * scales[k],
            "pooled": pooled[best],
            "upper_or_lower_limit": bool(abs(best) == max(TICKS)),
        }
        if k == "M":
            t = next(x for x in order if x != 0.0)
            nominations["nonzero_M"] = {
                "multiplier": scales[k],
                "tick": t,
                "slope": t * scales[k],
                "pooled": pooled[t],
                "upper_or_lower_limit": bool(abs(t) == max(TICKS)),
            }
        for x in TICKS:
            rows.append(
                {
                    "arm": k,
                    "tick": x,
                    "slope": x * scales[k],
                    "screen": raw[k][x],
                    "validation": extra[k].get(x),
                    "pooled": pooled.get(x),
                    "selected": int(x == best),
                }
            )
    dest = OUT / "posthoc" / f"{name}-additions.csv"
    write_rows(dest, rows)
    save_json(
        dest.with_suffix(".json"),
        {
            "source": b.spec,
            "screen": n,
            "validation": m,
            "summary": b.info,
            "choices": nominations,
            "grid": digest(dest),
        },
    )
    print(
        name,
        "development",
        raw["M"][0.0],
        extra["M"][0.0],
        [(k, v["tick"], round(v["pooled"], 7)) for k, v in nominations.items()],
        flush=True,
    )


def assess(b, role):
    name = b.name
    dest = OUT / "posthoc" / f"{name}-additions.csv"
    log = load(dest.with_suffix(".json"))
    assert log["grid"] == digest(dest) and log["source"] == b.spec and role in ROLES[name]
    choices = log["choices"]
    fold = cohort(name, role)
    if name == "transfer":
        out = RESULT
        cache = WORK
        with np.load(cache / "test-ndcg.npz") as f:
            reference = f["mix_distance"][:, 1]
    else:
        out = OUT / "assessment" / f"{name}-{role}"
        cache = CACHE / name / "events" / role
        with np.load(cache / "spatial-followup.npz") as f:
            reference = f["distance_mixture"][:, 1]
    data = defaultdict(list)
    for z, values, y in blocks(b, fold):
        data["Z"].append(rank(z, y, (100,))[:, 0])
        for k, x in choices.items():
            term = values[k.removeprefix("nonzero_")]
            scores = rank(z + np.float32(x["slope"]) * term, y, (100,))[:, 0]
            if not x["slope"]:
                np.testing.assert_array_equal(scores, data["Z"][-1])
            data[k].append(scores)
        for k in ("S", "C", "G"):
            data["fixed_" + k].append(
                rank(z + np.float32(choices["M"]["slope"]) * values[k], y, (100,))[:, 0]
            )
    events = {k: np.concatenate(v) for k, v in data.items()}
    np.testing.assert_allclose(events["Z"], reference, rtol=0, atol=2e-13)
    results = []
    for left, right in PAIRS:
        a, c = events[left], events[right]
        bounds = paired(a, c, len(PAIRS) * 4)
        results.append(
            dict(lhs=left, rhs=right, **paired(a, c), lo_84=bounds["lo"], hi_84=bounds["hi"])
        )
    write_rows(out / "spatial-additions.csv", results)
    save_arrays(cache / "spatial-additions.npz", **events)
    print(
        name,
        role,
        len(reference),
        [(r["lhs"], r["rhs"], round(r["delta"], 7)) for r in results],
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", choices=("fit", "score"))
    p.add_argument("names", nargs="+", choices=list(ROLES))
    args = p.parse_args()
    for name in args.names:
        b = inputs(name)
        if args.job == "fit":
            fit(b)
        else:
            for role in ROLES[name]:
                assess(b, role)
        del b
