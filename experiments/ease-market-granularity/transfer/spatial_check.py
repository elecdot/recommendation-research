"""Post hoc transfer of the geographic challenger. No access to the reserved propagation suffix."""

import argparse
import os
from collections import defaultdict
from types import SimpleNamespace

import numpy as np
from population import RESULT

# isort: split
from common import CACHE, KS, OUT, load, save_arrays, save_json
from context import context, development
from geo import (
    LEVELS,
    Average,
    bases,
    candidate_signals,
    combine,
    power,
    rms,
    score_choices,
    specs,
    take,
    xyz,
)
from graph import restricted, walk
from metrics import grid_kernel, paired
from operating import score_positions
from pivots import center_vector
from range_rank import block, plan
from readout import read_events
from runtime import Geo, Prior, kernel
from sealed import open_role, verify
from serving import ptr
from study import write_rows

TAGS = ("transferred_distance", "distance", "distance_mixture")


def dataset(name):
    ctx = context(name)
    graph = load(OUT / name / "chosen-graphs.json")["walk"]
    a, b = graph["alpha"], graph["penalty"]
    x = ctx.encoder.x
    freq = ctx.sc.freq
    raw = restricted(walk(x, a), freq, b, 0)
    scale = np.float32(center_vector(raw, freq).sum(dtype=float))
    normalized = raw.copy()
    normalized.data /= scale
    ref = Average(x, np.zeros_like(freq), a, b)
    with np.load(CACHE / name / "catalog.npz") as f:
        coords = f["coords"]
    assert np.all(np.isfinite(coords)) and np.all(abs(coords) <= np.array([90.0, 180.0]))
    return SimpleNamespace(
        w=normalized, scale=scale, d=freq.astype(float), ref=ref, xyz=xyz(coords), options={}
    )


def fit(name):
    model = dataset(name)
    a, b = development(name, "screen"), development(name, "validation")
    n, m = len(a.sample), len(b.sample)
    grid = list(specs("distance"))
    scores = score_choices(model, a, "distance", grid)
    values = dict(zip(grid, scores))
    ranked = sorted(grid, key=lambda k: -values[k])
    top = list(
        dict.fromkeys(ranked[:8] + [next(k for k in ranked if k[0] == w) for w in (True, False)])
    )
    other = score_choices(model, b, "distance", top)
    log = {k: float(v) for k, v in zip(top, other)}
    best = max(top, key=lambda k: (n * values[k] + m * log[k]) / (n + m))
    model.options["distance"] = best
    dev = list(bases(model, a, "distance"))
    sigmas = np.sqrt(np.mean([[rms(p, y), rms(q, y), rms(r, y)] for p, q, r, y in dev], axis=0))
    scale = sigmas[0] / sigmas[1:]

    def run(rows, points):
        params = plan([(x, 0.0, v) for x, v in points])
        results = []
        for p, s, t, y in rows:
            x = s * np.float32(scale[0])
            r = -t * np.float32(scale[1])
            results.append(block(grid_kernel(), params, (p, x, x, r, y), (100,), False)[0][:, :, 0])
        return np.concatenate(results).mean(0)

    choices = [(x, y) for x in LEVELS for y in LEVELS]
    first = dict(zip(choices, run(dev, choices)))

    def preference(k):
        return (-first[k], abs(k[0]) + abs(k[1]), k)

    order = sorted(choices, key=preference)
    x, y = order[0]
    d = (-1.0, -0.5, 0.0, 0.5, 1.0)
    local = sorted(
        {(x + max(abs(x) / 4, 0.03125) * u, y + max(abs(y) / 4, 0.03125) * v) for u in d for v in d}
        - set(choices)
    )
    first.update(zip(local, run(dev, local)))
    top = set(order[:5]) | set(sorted(local, key=preference)[:3]) | {(0.0, 0.0)}
    for i in range(2):
        top.add(next(p for p in order if p[i] == 0))
    top = sorted(top)
    second = dict(zip(top, run(bases(model, b, "distance"), top)))
    winner = max(
        top, key=lambda k: ((n * first[k] + m * second[k]) / (n + m), -abs(k[0]) - abs(k[1]))
    )
    record = {
        "geodesic": best,
        "transferred": load(RESULT / "distance.json")["winner"]["spec"],
        "winner": {"x": winner[0], "z": winner[1]},
        "factors": scale.tolist(),
        "distance": [
            {"key": k, "screen": float(values[k]), "validation": log.get(k)} for k in grid
        ],
        "mixture": [{"key": k, "screen": first[k], "validation": second.get(k)} for k in first],
    }
    save_json(OUT / "posthoc" / f"{name}-spatial.json", record)
    print(name, best, winner, log[best], second[winner], flush=True)


class Distance(Geo):
    def __init__(self, b, pars, mode):
        q = pars["transferred"] if mode == "transferred_distance" else pars["geodesic"]
        warm, g, kind, r, p = q
        hybrid = mode == "distance_mixture"
        a = pars["winner"]["x"] if hybrid else 1.0
        c = pars["winner"]["z"] if hybrid else 0.0
        l, z = pars["factors"] if hybrid else (1.0, 0.0)
        rate = b.ref.relation[0, 0] if c else 0.0
        self.arrays = {
            "integer": np.array([len(b.d), 0, 3, p, int(kind == "max")], np.int32),
            "scalar": np.array([a, c, l, z, b.scale], np.float32),
            "global_values": np.array([rate, r], np.float64),
            "weight": power(b.d, warm, g),
            "xyz": b.xyz,
        }
        if hybrid:
            self.arrays.update(wptr=b.w.indptr, wid=b.w.indices.astype(np.uint16), wval=b.w.data)
        if c:
            self.arrays.update(source=b.ref.sender, dest=b.ref.receiver)
        data = self.arrays
        assert len(b.d) < 65535 and b.xyz.shape == (len(b.d), 3) and b.xyz.dtype == np.float64
        assert b.w.indptr.dtype == np.int32 and b.w.data.dtype == np.float32
        self.model = m = Prior()
        m.n, m.groups, m.kind, m.power, m.nearest = map(int, data["integer"])
        m.coefficient, m.penalty, m.x_factor, m.z_factor, m.norm = map(float, data["scalar"])
        m.global_rate, m.radius = map(float, data["global_values"])
        for name in ("wptr", "wid", "wval", "xyz", "weight", "source", "dest"):
            setattr(m, name, ptr(data.get(name)))
        self.fn = kernel()


def score(name):
    verify(name)
    model = dataset(name)
    params = load(OUT / "posthoc" / f"{name}-spatial.json")
    models = {k: Distance(model, params, k) for k in TAGS}
    f = development(name, "validation")
    for h, y in take(f):
        p = (h @ model.w).toarray()
        d = model.ref.score(h) / model.scale
        for label, m in models.items():
            q = params["transferred"] if label == "transferred_distance" else params["geodesic"]
            expected = next(candidate_signals(model, h, "distance", [q]))
            if label == "distance_mixture":
                expected = combine(p, expected, d, params)
            ids, _, _, actual = m.predict(h, 100, True)
            mask = y != -2
            np.testing.assert_allclose(expected[mask], actual[mask], atol=2e-6, rtol=3e-5)
            np.testing.assert_array_equal(ids, np.argsort(-actual, axis=1, kind="stable")[:, :100])
    for role in ("test", "chronology") if name == "fsq" else ("test",):
        f = open_role(name, role, True)
        existing = read_events(name, role, ["packed"])["ndcg"]
        summaries = []
        sample = {}
        deltas = []
        for label, m in models.items():
            ids = m.predict(f.h, max(KS))[0]
            ndcg, recall = score_positions(ids, f, KS)
            sample[label] = ndcg
            for j, k in enumerate(KS):
                summaries.append(
                    {
                        "model": label,
                        "k": k,
                        "users": len(ids),
                        "ndcg": ndcg[:, j].mean(),
                        "recall": recall[:, j].mean(),
                    }
                )
            for key in ("full", "graph_walk", "walk_static_centered", "walk_centered_best"):
                r = paired(ndcg[:, 1], existing[key][:, 1], 36)
                deltas.append(dict(model=label, rival=key, **r))
            print(name, role, label, ndcg.mean(0), flush=True)
        out = OUT / "assessment" / f"{name}-{role}"
        write_rows(out / "spatial-followup.csv", summaries)
        write_rows(out / "spatial-followup-36.csv", deltas)
        save_arrays(CACHE / name / "events" / role / "spatial-followup.npz", **sample)


def timing(name):
    model = dataset(name)
    spec = load(OUT / "posthoc" / f"{name}-spatial.json")
    models = {k: Distance(model, spec, k) for k in TAGS}
    os.sched_setaffinity(0, {load(OUT / "timing/machine.json")["affinity"]})
    assert os.getenv("OMP_NUM_THREADS") == os.getenv("OPENBLAS_NUM_THREADS") == "1"
    h = development(name, "validation").h
    rng = np.random.default_rng(929875)
    x = h[rng.permutation(len(h.indptr) - 1)[:512]]
    stats = defaultdict(list)
    sizes = {}
    for k, m in models.items():
        sizes[k] = m.predict(x)[2]
    for _ in range(9):
        rows = x[rng.permutation(512)]
        for tag in rng.permutation(TAGS):
            models[tag].predict(rows[:16])
            stats[tag].append(models[tag].predict(rows)[1])
    write_rows(
        OUT / "posthoc" / f"{name}-spatial-cpu.csv",
        [
            {
                "label": k,
                "payload": models[k].payload(),
                "scratch": int(sizes[k]),
                "mean": np.mean(t),
                "median": np.median(t),
                "p95": np.quantile(t, 0.95),
            }
            for k, t in stats.items()
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", choices=("fit", "score", "time"))
    p.add_argument("platform", nargs="+", choices=("bright", "fsq"))
    argv = p.parse_args()
    for name in argv.platform:
        {"fit": fit, "score": score, "time": timing}[argv.job](name)
