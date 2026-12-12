"""Two nested query lengths on identical targets and eligibility, with paired fit controls."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from types import SimpleNamespace

import numpy as np
from cohorts import ARMS, BLOCKS, RESULT, WORK, sample, training
from fits import BASE, load_model

# isort: split
from arms import group_branch
from common import OUT, digest, load, read, save_arrays, save_json
from context import context
from graph import restricted, walk
from joint_support import flat
from metrics import rank, sweep
from operating import propagation_rules
from pivots import Propagation, center_vector
from stress import LEVELS, nominate
from study import write_rows


def choose_n(matrix, keep):
    if keep == matrix.nnz:
        return matrix
    assert 0 < keep < matrix.nnz and matrix.has_canonical_format
    limit = np.partition(matrix.data, matrix.nnz - keep)[matrix.nnz - keep]
    mask = matrix.data > limit
    mask[np.flatnonzero(matrix.data == limit)[: keep - mask.sum()]] = True
    out = matrix.copy()
    out.data[~mask] = 0.0
    out.eliminate_zeros()
    assert out.nnz == keep
    return out


def compact(sc, b):
    records = [r for r in read(RESULT / "fits.csv") if int(r["block"]) == b]
    assert len(records) == 3
    a, c = (min(int(r[key]) for r in records) for key in ("positive", "negative"))
    return SimpleNamespace(
        positive=choose_n(sc.positive, a), negative=choose_n(sc.negative, c), freq=sc.freq
    )


def multiplication(h, w):
    return (h @ w).toarray(order="C")


def queries(f, depth):
    for start in range(0, len(f.ids), 32):
        end = min(len(f.ids), start + 32)
        y = f.labels(start, end)
        for h in f.generate(depth, start, end):
            yield start, end, h, y


def grid(sc, broadcast, f, depth, options):
    score = {k: np.zeros((len(f.ids), len(v))) for k, v in options.items()}
    for a, b, h, y in queries(f, depth):
        p = multiplication(h, sc.positive)
        for key, v in (("M", multiplication(h, sc.negative)), ("G", broadcast.groups.score(h))):
            score[key][a:b] += sweep(p, v, options[key], y)[:, :, 0]
    return {key: (v * (depth / 6)).mean(0) for key, v in score.items()}


def calibrate(sc, branch, depth):
    screen, valid = sample("screen"), sample("validation")
    n, m = len(screen.ids), len(valid.ids)
    raw = grid(sc, branch, screen, depth, dict.fromkeys(("M", "G"), LEVELS))
    finalists = {k: sorted(set(nominate(LEVELS, v)) | {1.0}) for k, v in raw.items()}
    values = grid(sc, branch, valid, depth, finalists)
    record = {}
    for k, z in raw.items():
        v = dict(zip(finalists[k], values[k]))
        rows = []
        for b, s in zip(LEVELS, z):
            q = v.get(b)
            rows.append(
                {
                    "b": b,
                    "screen": s,
                    "validation": q,
                    "pooled": (s * n + q * m) / (n + m) if q is not None else None,
                }
            )
        rec = max(
            (r for r in rows if r["pooled"] is not None),
            key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]),
        )
        record[k] = {"winner": rec, "grid": rows}
    return record


def inputs(b, kind):
    if b == -1:
        ctx = context("fsq")
        return (
            ctx.sc,
            {"fixed": ctx.encoder.codes("visits-64"), "fresh": ctx.encoder.codes("visits-64")},
            ctx.degree,
            ctx.encoder.x,
        )
    sc, codes = load_model(b, kind)
    d, x = None, None
    if not b:
        with np.load(BASE / "degree.npz") as f:
            d = f["d"]
        x = training(0, "intact")
    return sc, codes, d, x


def direct(x):
    freq = x.getnnz(axis=0)
    ginfo = load(OUT / "fsq/chosen-graphs.json")["walk"]
    assert (ginfo["alpha"], ginfo["penalty"]) == (0.5, 0.1875)
    w = restricted(walk(x, 0.5), freq, 0.1875, 0)
    w.data /= np.float32(center_vector(w, freq).sum(dtype=float))
    rules = propagation_rules("fsq")
    out = {}
    for key, label in (("dynamic", "walk_centered_best"), ("static", "walk_static_centered")):
        s = rules[label]
        assert s["count"] == {"dynamic": 64, "static": 4}[key]
        out[key] = Propagation(w, freq, s["mode"], s["count"]), s
    return out


def controller(sc, codes, b, arm, d, x):
    branch = group_branch(sc, codes["fixed"], reuse=True)
    v, stats = flat(sc, codes["fixed"])
    fresh = group_branch(sc, codes["fresh"], reuse=True) if arm != "expected" else None
    trimmed = compact(sc, b) if b > 0 else None
    other = group_branch(trimmed, codes["fixed"], reuse=True) if trimmed else None
    system = direct(x) if x is not None else {}
    return SimpleNamespace(
        b=b,
        arm=arm,
        sc=sc,
        branch=branch,
        s=v,
        original=fresh,
        trim=trimmed,
        other=other,
        system=system,
        d=d,
        gamma=2.5 * sc.scale(d) if d is not None else None,
        stats=stats,
    )


def branches(c, h, slopes):
    sc = c.sc
    p = multiplication(h, sc.positive)
    m = multiplication(h, sc.negative)
    g = c.branch.groups.score(h)
    corr = multiplication(h, c.branch.explicit)
    yield "P", p
    yield "M", p + m
    yield "G", p + g
    yield "C", p + g + corr
    yield "S", p + multiplication(h, c.s)
    yield "Mplus", p + m - corr
    yield "Mtuned", p + np.float32(slopes["M"]["winner"]["b"]) * m
    yield "Gtuned", p + np.float32(slopes["G"]["winner"]["b"]) * g
    if c.original is not None:
        own = c.original.groups.score(h)
        yield "Gfresh", p + own
    if c.trim:
        p2 = multiplication(h, c.trim.positive)
        yield "Pcount", p2
        yield "Mcount", p2 + multiplication(h, c.trim.negative)
        yield "Gcount", p2 + c.other.groups.score(h)
    if c.d is None:
        return
    wh = h[:, sc.warm]
    e = (wh @ sc.octave_hist.T).toarray() @ sc.mean
    degree = (wh @ sc.degree_hist.T).toarray() @ np.asarray(c.d, np.float32)
    d = np.zeros_like(p)
    d[:, sc.warm] = degree[:, sc.codes]
    base = p - 1.5 * e + np.float32(c.gamma) * d
    yield "B", base
    yield "BM", base + (m - d)
    yield "BG", base + (own - d)
    yield "BC", base + (c.original.score(h) - d)
    yield "BGfixed", base + (g - d)
    for label, (method, spec) in c.system.items():
        op = method.run(h)
        if label == "dynamic":
            yield "walk", op.first
        yield (
            label,
            op.first + np.float32(spec["lambda"]) * op.second - np.float32(spec["nu"]) * op.prior,
        )


def run(c, f, depth, slopes, diagnose=False):
    n = len(f.ids)
    out = defaultdict(lambda: np.zeros(n))
    weight = depth / 6
    for a, b, h, y in queries(f, depth):
        reference = None
        for label, values in branches(c, h, slopes):
            ndcg = rank(values, y, (100,))[:, 0]
            out[label][a:b] += weight * ndcg
            if label == "P":
                reference = ndcg
            if diagnose and label in ("P", "M", "G"):
                covered = np.sum((values > 0) & (y != -2), axis=1)
                out[label + "_none"][a:b] += weight * (covered == 0)
                out[label + "_less100"][a:b] += weight * (covered < 100)
                out[label + "_changed"][a:b] += weight * (abs(ndcg - reference) > 1.0e-12)
    if diagnose:
        out["warm_target"] = f.y[:, c.sc.freq > 0].getnnz(axis=1) / f.y.getnnz(axis=1)
    return dict(out)


def specpath(block, kind):
    return RESULT / "choices" / f"{block}-{kind}.json"


def cached(block, kind, role):
    return WORK / role / f"{block}-{kind}.npz"


def fit_or_score(block, kind, job):
    path = specpath(block, kind)
    target = cached(block, kind, job)
    if job == "development" and path.is_file():
        saved = load(path)
        assert saved["outcomes"] == digest(target)
        return saved
    assert job in ("development", "test")
    if job == "development":
        assert not (WORK / "test.npz").exists()
    if job == "test":
        assert digest(path) == load(RESULT / "lock.json")["choices"][path.name]
    sc, codes, d, x = inputs(block, kind)
    c = controller(sc, codes, block, kind, d, x)
    choices = {}
    outcomes = {}
    for depth in (2, 6):
        if job == "development":
            choice = calibrate(sc, c.branch, depth)
            result = run(c, sample("validation"), depth, choice, True)
            for key in ("M", "G"):
                rec = choice[key]
                np.testing.assert_allclose(
                    result[key + "tuned"].mean(), rec["winner"]["validation"], rtol=0, atol=2.0e-7
                )
                native = next(r for r in rec["grid"] if r["b"] == 1.0)
                np.testing.assert_allclose(
                    result[key].mean(), native["validation"], rtol=0, atol=2.0e-7
                )
            choices[str(depth)] = choice
        else:
            choice = load(path)["rules"][str(depth)]
            result = run(c, sample("test"), depth, choice)
        outcomes.update({k + str(depth): v for k, v in result.items()})
    save_arrays(target, **outcomes)
    saved = {
        "block": block,
        "arm": kind,
        "role": job,
        "outcomes": digest(target),
        "rules": choices,
        "scale": c.gamma,
        "stats": c.stats,
        "avg": {k: float(v.mean()) for k, v in outcomes.items()},
    }
    save = path if job == "development" else target.with_suffix(".json")
    save_json(save, saved)
    return saved


def cases():
    return [(-1, "intact"), (0, "intact")] + [(b, k) for b in BLOCKS for k in ARMS]


def evaluate(job, workers, blocks=None):
    todos = [(b, k) for b, k in cases() if blocks is None or b in blocks]
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        jobs = [pool.submit(fit_or_score, b, k, job) for b, k in todos]
        for f in as_completed(jobs):
            r = f.result()
            print(job, r["block"], r["arm"], "complete", flush=True)
    if blocks is None:
        rows = []
        for f in jobs:
            case = f.result()
            rows.extend(
                {"block": case["block"], "arm": case["arm"], "score": key, "mean": val}
                for key, val in case["avg"].items()
            )
        write_rows(RESULT / f"{job}-scores.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--blocks", nargs="+", type=int)
    args = p.parse_args()
    evaluate("development", args.workers, args.blocks)
