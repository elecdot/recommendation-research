"""Geographic challengers for the independent sparse-history population."""

from itertools import product
from types import SimpleNamespace

import numpy as np
from population import RESULT, WORK
from split import profiles, training

# isort: split
from area_screen import Average
from arms import permute_markets
from common import digest, load, save_json
from competitors import ALPHA, BETA, score_graph
from geo_cohorts import grid_cells
from graph import restricted, walk
from metrics import grid_kernel, rank
from pivots import center_vector
from range_rank import block, plan
from scipy import sparse
from study import write_rows

POWERS = (0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0)
LEVELS = sorted({0.0} | {s * 2.0**t for s in (-1.0, 1.0) for t in range(-7, 9)})
RADII = (0.1, 0.5, 2.0, 10.0, 25.0, 100.0)
MODES = ("regional", "distance", "area")


def system(name, screen, valid):
    del name
    x, _, _ = training()
    freq = x.getnnz(axis=0)
    entries = []
    for a in ALPHA:
        base = walk(x, a)
        for b in BETA:
            w = restricted(base, freq, b, 0)
            entries.append(
                {
                    "alpha": a,
                    "penalty": b,
                    "screen": score_graph(screen, w),
                    "validation": "",
                    "pooled": "",
                }
            )
    top = sorted(entries, key=lambda r: -r["screen"])[:5]
    for r in top:
        w = restricted(walk(x, r["alpha"]), freq, r["penalty"], 0)
        r["validation"] = score_graph(valid, w)
        r["pooled"] = 0.5 * (r["screen"] + r["validation"])
    best = max(top, key=lambda r: r["pooled"])
    graph = restricted(walk(x, best["alpha"]), freq, best["penalty"], 0)
    storage = WORK / "walk.npz"
    sparse.save_npz(storage, graph)
    scale = float(np.float32(center_vector(graph, freq).sum(dtype=float)))
    write_rows(RESULT / "direct-grid.csv", entries)
    save_json(
        RESULT / "walk.json", dict(**best, sha256=digest(storage), scale=scale, nnz=graph.nnz)
    )
    print("Direct", best, "scale", scale, flush=True)


def xyz(coords):
    lat, lon = np.radians(coords).T
    return np.ascontiguousarray(
        np.column_stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    )


def bundle():
    x, coords, market = training()
    meta = load(RESULT / "walk.json")
    file = WORK / "walk.npz"
    assert meta["sha256"] == digest(file)
    direct = sparse.load_npz(file)
    w = direct.copy()
    scale = np.float32(meta["scale"])
    w.data /= scale
    avg = Average(x, market, meta["alpha"], meta["penalty"])
    global_ref = Average(x, np.zeros_like(market), meta["alpha"], meta["penalty"])
    return SimpleNamespace(
        x=x,
        xyz=xyz(coords),
        coords=coords,
        labels=market,
        d=x.getnnz(axis=0).astype(float),
        w=w,
        raw=direct,
        scale=scale,
        params=meta,
        v=avg,
        ref=global_ref,
    )


def specs(label):
    if label == "regional":
        for warm, g, t in product((True, False), POWERS, POWERS):
            yield (warm, g, t)
    elif label == "distance":
        for combine, r, q, warm, g in product(("sum", "max"), RADII, (1, 2), (True, False), POWERS):
            yield (warm, g, combine, r, q)
    else:
        raise ValueError(label)


def power(d, warm, g):
    if warm:
        return np.where(d > 0, np.maximum(d, 1.0) ** g, 0.0)
    return (d + 1.0) ** g


def radial(xyz, h):
    # Chords avoid cancellation near zero under different dot-product implementations.
    square=np.zeros((h.nnz,len(xyz)),float)
    for axis in range(3):
        square+=np.square(xyz[h.indices,axis,None]-xyz[None,:,axis])
    result=2.*6371.0088*np.arcsin(np.minimum(1.,.5*np.sqrt(square)))
    assert np.all(np.diff(h.indptr) > 0)
    return result


def candidate_signals(b, h, label, options):
    if label == "regional":
        counts = (h @ b.v.assignment).toarray()[:, b.v.codes]
        totals = np.maximum(1.0, b.v.total[b.v.codes])
        for warm, g, t in options:
            yield np.ascontiguousarray(counts * (power(b.d, warm, g) / totals**t), np.float32)
    elif label == "distance":
        dist = radial(b.xyz, h)
        old = None
        for warm, g, combine, r, q in options:
            if old != (combine, r, q):
                scores = 1.0 / (1.0 + dist / r)
                if q == 2:
                    scores *= scores
                method = np.add if combine == "sum" else np.maximum
                values = method.reduceat(scores, h.indptr[:-1], axis=0)
                old = (combine, r, q)
            yield np.ascontiguousarray(values * power(b.d, warm, g), np.float32)
    else:
        raise ValueError(label)


def take(fold):
    for start in range(0, len(fold.sample), 32):
        end = min(start + 32, len(fold.sample))
        yield fold.h[start:end], fold.labels(start, end)


def score_choices(b, f, label, options):
    out = []
    for h, y in take(f):
        values = [rank(s, y, (100,))[:, 0] for s in candidate_signals(b, h, label, options)]
        out.append(np.column_stack(values))
    return np.concatenate(out).mean(0)


def simple_search(b, first, second, label):
    grid = list(specs(label))
    a = score_choices(b, first, label, grid)
    scores = dict(zip(grid, a))
    order = sorted(grid, key=lambda k: -scores[k])
    finalists = list(
        dict.fromkeys(
            order[:8] + [next(k for k in order if k[0] == warm) for warm in (True, False)]
        )
    )
    v = dict(zip(finalists, score_choices(b, second, label, finalists)))
    rows = []
    for k, r in scores.items():
        rows.append(
            {
                "spec": k,
                "screen": r,
                "validation": v.get(k),
                "pooled": 0.5 * (r + v[k]) if k in v else None,
            }
        )
    best = max((r for r in rows if r["pooled"] is not None), key=lambda r: r["pooled"])
    save_json(RESULT / (label + ".json"), {"winner": best, "grid": rows})
    print(label, best, flush=True)


def inputs(b, h, key):
    if key == "area":
        return b.v.score(h) / b.scale
    return next(candidate_signals(b, h, key, [b.options[key]]))


def bases(b, f, label):
    for h, y in take(f):
        yield (h @ b.w).toarray(order="C"), inputs(b, h, label), b.ref.score(h) / b.scale, y


def rms(a, y):
    mask = y != -2
    n = mask.sum(1)
    total = np.where(mask, a, 0.0).sum(1, dtype=float)
    squared = np.where(mask, a * a, 0.0).sum(1, dtype=float)
    return np.mean(squared / n - (total / n) ** 2)


def tune(b, first, second, label):
    dev = list(bases(b, first, label))
    scales = np.sqrt(np.mean([[rms(p, y), rms(q, y), rms(r, y)] for p, q, r, y in dev], axis=0))
    factor = scales[0] / scales[1:]
    assert np.all(np.isfinite(factor)) and min(factor) > 0

    def run(batch, grid):
        p = plan([(x, 0.0, y) for x, y in grid])
        rows = []
        for base, signal, global_ref, truth in batch:
            a = signal * np.float32(factor[0])
            c = -global_ref * np.float32(factor[1])
            rows.append(block(grid_kernel(), p, (base, a, a, c, truth), (100,), False)[0][:, :, 0])
        return np.concatenate(rows).mean(0)

    coarse = list(product(LEVELS, LEVELS))
    scored = dict(zip(coarse, run(dev, coarse)))

    def order(key):
        return (-scored[key], abs(key[0]) + abs(key[1]), key)

    ordered = sorted(coarse, key=order)
    x, y = ordered[0]
    offsets = (-1, -0.5, 0, 0.5, 1)
    refined = sorted(
        {
            (x + i * max(abs(x) / 4, 0.03125), y + j * max(abs(y) / 4, 0.03125))
            for i, j in product(offsets, repeat=2)
        }
        - set(coarse)
    )
    scored.update(zip(refined, run(dev, refined)))
    shortlist = set(ordered[:5]) | set(sorted(refined, key=order)[:3]) | {(0.0, 0.0)}
    for j in range(2):
        shortlist.add(next(k for k in ordered if k[j] == 0))
    candidates = sorted(shortlist)
    v = dict(zip(candidates, run(bases(b, second, label), candidates)))
    rows = []
    for key, r in scored.items():
        rows.append(
            {
                "x": key[0],
                "z": key[1],
                "screen": r,
                "validation": v.get(key),
                "pooled": 0.5 * (r + v[key]) if key in v else None,
            }
        )
    best = max(
        (r for r in rows if r["pooled"] is not None),
        key=lambda r: (r["pooled"], -abs(r["x"]) - abs(r["z"])),
    )
    rec = {"winner": best, "factors": factor.tolist(), "grid": rows}
    save_json(RESULT / ("mixture-" + label + ".json"), rec)
    print(label, "mixture", best, flush=True)


def geography(b):
    a, beta = b.params["alpha"], b.params["penalty"]
    return {
        k: Average(b.x, codes, a, beta)
        for k, codes in (
            ("permuted", permute_markets(b.labels, b.d, 258151)),
            ("coarse", grid_cells(b.coords, 1.0)),
            ("fine", grid_cells(b.coords, 0.25)),
        )
    }


def combine(base, v, r, params):
    theta = params["winner"]
    a, c = params["factors"]
    return (
        base
        + np.float32(theta["x"]) * (v * np.float32(a))
        - np.float32(theta["z"]) * (r * np.float32(c))
    )


def configure(b):
    b.options = {
        key: load(RESULT / (key + ".json"))["winner"]["spec"] for key in ("regional", "distance")
    }
    return b


def controls(b, fold):
    from collections import defaultdict

    out = defaultdict(list)
    extra = geography(b)
    diag = b.v.relation.diagonal()
    plans = {k: load(RESULT / f"mixture-{k}.json") for k in MODES}
    for h, y in take(fold):
        raw = (h @ b.raw).toarray(order="C")
        p = (h @ b.w).toarray(order="C")
        out["direct"].append(rank(raw, y))
        out["normalized"].append(rank(p, y))
        r = b.ref.score(h) / b.scale
        out["global"].append(rank(r, y))
        out["popularity"].append(rank(np.broadcast_to(b.d, h.shape), y))
        for key in MODES:
            v = inputs(b, h, key)
            out[key].append(rank(v, y))
            out["mix_" + key].append(rank(combine(p, v, r, plans[key]), y))
        for key, ref in extra.items():
            out[key].append(rank(ref.score(h) / b.scale, y))
        group_mass = (h.multiply(b.v.sender) @ b.v.assignment).toarray()
        own = group_mass[:, b.v.codes] * diag[b.v.codes] * b.v.receiver
        out["same_only"].append(rank(own.astype(np.float32) / b.scale, y))
    return {k: np.concatenate(v) for k, v in out.items()}


def run():
    assert not (WORK / "test-y.npz").exists()
    screen, valid = profiles("screen"), profiles("validation")
    if not (RESULT / "walk.json").exists():
        system("transfer", screen, valid)
    b = bundle()
    if not (RESULT/"chord-verified.json").exists() and (RESULT/"geography-validation.json").exists():
        for title in ("distance","mixture-distance","geography-validation"):
            archive=RESULT/(title+"-cosine.json")
            if not archive.is_file():save_json(archive,load(RESULT/(title+".json")))
    for key in ("regional", "distance"):
        if not (RESULT / (key + ".json")).exists() or (key=="distance" and not (RESULT/"chord-verified.json").is_file()):
            simple_search(b, screen, valid, key)
    configure(b)
    for key in MODES:
        if not (RESULT / f"mixture-{key}.json").exists() or (key=="distance" and not (RESULT/"chord-verified.json").is_file()):
            tune(b, screen, valid, key)
    provisional = controls(b, valid)
    save_json(RESULT/"chord-verified.json", {"distance":"spherical chord","units":"km","radius":6371.0088})
    for key in (*MODES, "direct"):
        if key != "area":
            r = load(RESULT / ("walk.json" if key == "direct" else key + ".json"))
            v = r.get("winner", r)["validation"]
            np.testing.assert_allclose(provisional[key][:, 1].mean(), v, rtol=0, atol=1e-12)
        if key != "direct":
            rec = load(RESULT / f"mixture-{key}.json")
            np.testing.assert_allclose(
                provisional["mix_" + key][:, 1].mean(),
                rec["winner"]["validation"],
                rtol=0,
                atol=2e-6,
            )
    save_json(
        RESULT / "geography-validation.json",
        {k: v.mean(0).tolist() for k, v in provisional.items()},
    )
    print({k: round(float(v[:, 1].mean()), 7) for k, v in provisional.items()})


if __name__ == "__main__":
    run()
