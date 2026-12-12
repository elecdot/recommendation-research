"""Post-review tests for information lost by keeping just the binary negative support."""

import argparse
from collections import defaultdict
from itertools import product

import numpy as np
from spatial_additions import ROLES, TICKS, cohort, inputs

# isort: split
from common import CACHE, OUT, digest, load, read, save_arrays, save_json
from geo import rms, take
from metrics import grid_kernel, paired, rank
from population import RESULT
from range_rank import block, plan
from study import write_rows

SINGLES = ("N", "M", "W4", "T", "A", "J")
JOINT = {"NM": "M", "NW4": "W4"}
ALL = (*SINGLES, *JOINT)
PAIRS = (
    [(k, "Z") for k in ("T", "A", "J")]
    + [("N", k) for k in ("T", "A", "J", "W4")]
    + [(k, "N") for k in JOINT]
    + list(JOINT.items())
    + [("NW4", "NM")]
)
assert len(PAIRS) == 12


def iterate(b, f):
    m = b.ctx.sc.negative
    a = b.ctx.sc.positive.sign()
    n = b.binary
    j = b.static.operator.sign()
    assert a.multiply(n).nnz == 0 and n.nnz == m.nnz
    t = (a + n).tocsr()
    assert t.nnz == a.nnz + n.nnz and np.all(t.data == 1.0)
    for h, y in take(f):
        z = b.op.predict(h, 100, True)[3]
        np.testing.assert_array_equal(y == -2, np.isneginf(z))
        z[y == -2] = 0.0
        values = {
            k: (h @ v).toarray(order="C")
            for k, v in (("M", m), ("N", n), ("J", j), ("A", a), ("T", t))
        }
        np.testing.assert_array_equal(values["T"] - values["A"], values["N"])
        w = b.static.run(h)
        values["W4"] = np.ascontiguousarray(w.second - w.prior)
        yield z, values, y


def search(rows, scales, levels):
    results = defaultdict(list)
    configs = {
        k: plan([(x * scales["N"], 0.0, y * scales[JOINT.get(k, k)]) for x, y in levels[k]])
        for k in ALL
    }
    for z, values, truth in rows:
        for k in ALL:
            feats = (z, values["N"], z, values[JOINT.get(k, k)], truth)
            vals = block(grid_kernel(), configs[k], feats, (100,), False)[0][:, :, 0]
            results[k].append(vals)
    return {k: dict(zip(levels[k], np.concatenate(data).mean(0))) for k, data in results.items()}


def ordered(d):
    return sorted(d, key=lambda k: (-d[k], abs(k[0]) + abs(k[1]), k))


def archived(name):
    file = OUT / "posthoc" / f"{name}-additions.csv"
    vals = read(file)
    doc = load(file.with_suffix(".json"))
    assert digest(file) == doc["grid"]
    return doc, {(r["arm"], float(r["tick"])): r for r in vals}


def fit(b):
    meta, existing = archived(b.name)
    first, second = (cohort(b.name, k) for k in ("screen", "validation"))
    n, m = len(first.sample), len(second.sample)
    assert meta["screen"] == n and meta["validation"] == m and meta["source"] == b.spec
    rows = list(iterate(b, first))
    scales = {}
    var = np.mean([rms(z, y) for z, _, y in rows])
    for k in SINGLES:
        scales[k] = float(np.sqrt(var / np.mean([rms(v[k], y) for _, v, y in rows])))
    levels = {
        k: list(product(TICKS, TICKS)) if k in JOINT else [(0.0, y) for y in TICKS] for k in ALL
    }
    raw = search(rows, scales, levels)
    del rows
    shortlist = {}
    for k in SINGLES:
        order = ordered(raw[k])
        shortlist[k] = sorted(
            {
                *order[:5],
                (0.0, 0.0),
                next(x for x in order if x[1] < 0),
                next(x for x in order if x[1] > 0),
            }
        )
    for k, f in JOINT.items():
        shortlist[k] = sorted(
            set(ordered(raw[k])[:5]) | {(t, 0.0) for _, t in shortlist["N"]} | set(shortlist[f])
        )
        for t in TICKS:
            assert raw[k][t, 0.0] == raw["N"][0.0, t]
            assert raw[k][0.0, t] == raw[f][0.0, t]
    validated = search(iterate(b, second), scales, shortlist)
    for k in ("N", "M", "W4"):
        tag = "binary" if k == "N" else k
        for t in TICKS:
            old = existing[tag, t]
            np.testing.assert_allclose(float(old["screen"]), raw[k][0.0, t], atol=1e-13, rtol=0.0)
            assert bool(old["validation"]) == ((0.0, t) in validated[k])
            if old["validation"]:
                np.testing.assert_allclose(
                    float(old["validation"]), validated[k][0.0, t], atol=1e-13, rtol=0.0
                )
    trial = []
    choices = {}
    for k in ALL:
        pooled = {x: (n * raw[k][x] + m * validated[k][x]) / (n + m) for x in shortlist[k]}
        best = ordered(pooled)[0]
        for pair in levels[k]:
            x, y = pair
            record = {
                "arm": k,
                "x": x,
                "y": y,
                "count": x * scales["N"],
                "other": y * scales[JOINT.get(k, k)],
                "screen": raw[k][pair],
                "validation": validated[k].get(pair),
                "pooled": pooled.get(pair),
                "selected": int(pair == best),
            }
            trial.append(record)
            if pair == best:
                choices[k] = record
    for k, f in JOINT.items():
        assert choices[k]["pooled"] + 1.0e-13 >= max(choices[f]["pooled"], choices["N"]["pooled"])
    dest = OUT / "posthoc" / f"{b.name}-count-audit.csv"
    write_rows(dest, trial)
    save_json(
        dest.with_suffix(".json"),
        {"scales": scales, "choices": choices, "grid": digest(dest), "mixture": b.spec},
    )
    print(
        b.name,
        [(k, r["x"], r["y"], round(float(r["pooled"]), 7)) for k, r in choices.items()],
        flush=True,
    )


def evaluate(b, role):
    assert role in ROLES[b.name]
    name = b.name
    path = OUT / "posthoc" / f"{name}-count-audit.csv"
    params = load(path.with_suffix(".json"))
    assert params["grid"] == digest(path) and params["mixture"] == b.spec
    choices = params["choices"]
    fold = cohort(name, role)
    items = defaultdict(list)
    for z, columns, y in iterate(b, fold):
        items["Z"].append(rank(z, y, (100,))[:, 0])
        for k, v in choices.items():
            q = (
                z
                + np.float32(v["count"]) * columns["N"]
                + np.float32(v["other"]) * columns[JOINT.get(k, k)]
            )
            items[k].append(rank(q, y, (100,))[:, 0])
    vals = {k: np.concatenate(a) for k, a in items.items()}
    base = CACHE / name if name == "transfer" else CACHE / name / "events" / role
    with np.load(base / "spatial-additions.npz") as f:
        for k in ("Z", "N", "M", "W4"):
            np.testing.assert_allclose(
                vals[k], f["binary" if k == "N" else k], rtol=0.0, atol=2e-13
            )
    for k, f in JOINT.items():
        if choices[k]["other"] == 0.0 and choices[k]["count"] == choices["N"]["other"]:
            np.testing.assert_array_equal(vals[k], vals["N"])
        if choices[k]["count"] == 0.0 and choices[k]["other"] == choices[f]["other"]:
            np.testing.assert_array_equal(vals[k], vals[f])
    stats = []
    for x, y in PAIRS:
        q = paired(vals[x], vals[y], len(PAIRS) * 4)
        stats.append(dict(lhs=x, rhs=y, **paired(vals[x], vals[y]), lo_48=q["lo"], hi_48=q["hi"]))
    save_arrays(base / "spatial-count.npz", **vals)
    target = RESULT if name == "transfer" else OUT / "assessment" / f"{name}-{role}"
    write_rows(target / "spatial-count.csv", stats)
    print(name, role, [(r["lhs"], r["rhs"], round(r["delta"], 7)) for r in stats], flush=True)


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
                evaluate(b, role)
        del b
