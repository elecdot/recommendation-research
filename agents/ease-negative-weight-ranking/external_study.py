"""Gowalla transfer test fixed after the historical-split review."""

import json
from array import array
from hashlib import file_digest
from itertools import product

import numpy as np
from breakdown import top
from data import ART, RESULTS, graph_source_file, matrix
from gated_magnitudes import evaluate as evaluate_gated
from gated_magnitudes import packed
from graph import restricted, walk
from scipy import sparse
from scoring import Fold, components, load_fold
from study import GRID, families, read_rows, validate, write_rows
from summarize import contrast
from tuning import finalists, refine
from verify import check_weights

NAME = "gowalla"
RIDGES = [32, 128, 256, 512, 2048]
GOWALLA_HASHES = {
    "train.txt": "7244696fdeb23911319cf7b689f2e15a3c4c92549c873a5677b44e3f13cc3e62",
    "test.txt": "099a2a73924e4b754dc6efd730d764f492321b53c38eb93298850c83acf57be3",
}


def prepare():
    files = GOWALLA_HASHES
    us, it = array("i"), array("i")
    for fn, digest in files.items():
        path = graph_source_file("gowalla", fn)
        with path.open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == digest
        with path.open("rb") as f:
            for line in f:
                user, *venues = map(int, line.split())
                us.extend([user] * len(venues))
                it.extend(venues)
    x = matrix(us, it)
    eligible = np.flatnonzero(x.getnnz(axis=1) >= 5)
    users = np.random.RandomState(311207).permutation(eligible)
    n = len(users)
    groups = np.split(users, [n // 2, 3 * n // 4])
    assert len(np.unique(users)) == n
    cols = np.random.default_rng(130319).permutation(x.shape[1])
    folder = ART / NAME
    folder.mkdir(parents=True, exist_ok=True)
    np.save(folder / "item-ids.npy", cols)
    meta = {"catalog": x.shape[1], "eligible": n, "positive_pairs": x.nnz, "hashes": files}
    for label, ids in zip(("fit", "val", "test"), groups):
        ids = np.sort(ids)
        np.save(folder / f"{label}-ids.npy", ids)
        graph = x[ids].tocsr()
        meta[label + "_users"] = len(ids)
        meta[label + "_events"] = graph.nnz
        if label == "fit":
            graphs = {"fit-full": graph}
        else:
            rng = np.random.RandomState(92137 if label == "val" else 67219)
            y = graph.copy()
            y.data.fill(0)
            for lo, hi in zip(y.indptr[:-1], y.indptr[1:]):
                y.data[lo + rng.choice(hi - lo, round(0.8 * (hi - lo)), False)] = 1
            y.eliminate_zeros()
            graphs = {f"{label}-target": y, f"{label}-history": (graph - y).tocsr()}
        for key, g in graphs.items():
            g = g[:, cols].tocsr()
            g.sort_indices()
            sparse.save_npz(folder / f"{key}.npz", g)
            meta[key] = g.nnz
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "split.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")
    print(meta, flush=True)


def select_base():
    validate(NAME, "full", RIDGES, ["p01"], GRID)
    for ridge in RIDGES:
        refine(NAME, "full", "p01", ridge)
        finalists(NAME, "full", "p01", ridge)
    pool = []
    for p in sorted((RESULTS / "final-validation").glob("gowalla-*.csv")):
        pool.extend(read_rows(p))
    best = {}
    for r in pool:
        order = (
            float(r["ndcg100"]),
            -abs(float(r["b"])),
            -abs(float(r["a"]) - float(r["b"])),
            -float(r["ridge"]),
        )
        for fam in families(r):
            if fam not in best or order > best[fam][0]:
                best[fam] = (order, r)
    write_rows(RESULTS / "choices.csv", [dict(family=f, **r) for f, (_, r) in sorted(best.items())])


def direct_scores(f, graph, ks, candidate_counts=None):
    # All three-step candidates have strictly positive scores. Supplying fewer
    # than k venues leaves the original ideal denominator intact.
    discounts = 1 / np.log2(np.arange(max(ks)) + 2)
    ideal = np.r_[0, np.cumsum(discounts)]
    out = np.zeros((len(f.sample), len(ks)))
    for start in range(0, len(f.sample), 96):
        end = min(start + 96, len(f.sample))
        h = f.h[start:end]
        y = f.y[start:end]
        scores = (h @ graph).tocsr()
        scores.sort_indices()
        for local in range(end - start):
            sl = slice(*scores.indptr[local : local + 2])
            items = scores.indices[sl]
            s = scores.data[sl]
            eligible = ~np.isin(
                items, h.indices[h.indptr[local] : h.indptr[local + 1]], assume_unique=True
            )
            items, s = items[eligible], s[eligible]
            if candidate_counts is not None:
                candidate_counts[start + local] = len(items)
            if not len(items):
                continue
            rank = items[top(s, min(max(ks), len(s)))]
            desired = y.indices[y.indptr[local] : y.indptr[local + 1]]
            dcg = np.cumsum(discounts[: len(rank)] * np.isin(rank, desired, assume_unique=True))
            for j, k in enumerate(ks):
                out[start + local, j] = dcg[min(k, len(rank)) - 1] / ideal[min(k, len(desired))]
    return out


def select_graph():
    folder = ART / NAME
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    freq = x.getnnz(axis=0)
    f = load_fold(folder, "val", 1024)
    grid = list(product((0, 0.25, 0.5, 0.75, 1, 1.25, 1.5), (0, 0.125, 0.25, 0.5, 0.75, 1)))

    def scores(fold, pairs):
        table = {}
        for a in sorted({p[0] for p in pairs}):
            base = walk(x, a)
            for _, b in (p for p in pairs if p[0] == a):
                table[a, b] = direct_scores(fold, restricted(base, freq, b, 0), [100]).mean()
        return table

    screen = scores(f, grid)
    aa, bb = max(screen, key=screen.get)
    extra = set(
        product(
            (max(0, aa - 0.125), max(0, aa - 0.0625), aa, aa + 0.0625, aa + 0.125),
            (max(0, bb - 0.125), max(0, bb - 0.0625), bb, bb + 0.0625, bb + 0.125),
        )
    ) - set(screen)
    screen.update(scores(f, extra))
    nominated = sorted(screen, key=lambda p: (-screen[p], p))[:6]
    full = load_fold(folder, "val")
    other = np.setdiff1d(full.sample, f.sample)
    idx = np.sort(np.random.default_rng(48791).choice(other, min(2048, len(other)), False))
    rest = Fold(*(m[idx] for m in (full.h, full.y, full.dislikes, full.known_dislikes)), idx)
    final = {
        p: (len(f.sample) * screen[p] + len(idx) * v) / (len(f.sample) + len(idx))
        for p, v in scores(rest, nominated).items()
    }
    write_rows(
        RESULTS / "walk-validation.csv",
        [
            {"alpha": a, "beta": b, "screen": v, "adjudicated": final.get((a, b), "")}
            for (a, b), v in sorted(screen.items())
        ],
    )
    a, b = max(final, key=final.get)
    write_rows(RESULTS / "walk-choice.csv", [{"alpha": a, "beta": b, "ndcg100": final[a, b]}])


def nonzero(stage):
    folder = ART / NAME
    cfg = next(r for r in read_rows(RESULTS / "choices.csv") if r["family"] == "split")
    ridge, a, b = [float(cfg[k]) for k in ("ridge", "a", "b")]
    path = RESULTS / "nonzero-choices.csv"
    if stage == "val":
        rows = read_rows(RESULTS / "gated-validation/gowalla.csv")
        small = load_fold(folder, "val", 1024)
        full = load_fold(folder, "val")
        other = np.setdiff1d(full.sample, small.sample)
        idx = np.sort(np.random.default_rng(48791).choice(other, min(2048, len(other)), False))
        rest = Fold(*(v[idx] for v in (full.h, full.y, full.dislikes, full.known_dislikes)), idx)
        nominees = []
        for direction in (-1, 1):
            pool = [
                r for r in rows if int(r["direct_positive"]) == 0 and direction * float(r["t"]) >= 0.25
            ]
            nominees.extend(
                dict(direction=direction, **r)
                for r in sorted(pool, key=lambda d: -float(d["ndcg100"]))[:3]
            )
        rules = [(0, *(float(r[k]) for k in ("z", "w", "t"))) for r in nominees]
        values = evaluate_gated(packed(folder, ridge, a, b, rest), rules, [100])[:, :, 0].mean(0)
        for r, val in zip(nominees, values):
            r["pooled"] = (len(small.sample) * float(r["ndcg100"]) + len(idx) * val) / (
                len(small.sample) + len(idx)
            )
        write_rows(RESULTS / "nonzero-validation.csv", nominees)
        write_rows(
            path,
            [
                max((r for r in nominees if r["direction"] == d), key=lambda r: r["pooled"])
                for d in (-1, 1)
            ],
        )
    else:
        locked = read_rows(path)
        rules = [(0, *(float(r[k]) for k in ("z", "w", "t"))) for r in locked]
        f = load_fold(folder, "test")
        values = evaluate_gated(packed(folder, ridge, a, b, f), rules, [20, 100, 500])
        no_missing = np.load(folder / "events-gated-audit.npz")["without_indirect_negative"]
        out = []
        for r, events in zip(locked, values.transpose(1, 0, 2)):
            for j, k in enumerate((20, 100, 500)):
                out.append(
                    dict(
                        direction=r["direction"],
                        k=k,
                        t=r["t"],
                        **contrast(events[:, j], no_missing[:, j], 2 if k == 100 else 1),
                    )
                )
        write_rows(RESULTS / "nonzero-test.csv", out)


def outcome():
    folder = ART / NAME
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    val = read_rows(RESULTS / "walk-choice.csv")[0]
    f = load_fold(folder, "test")
    roles = [set(np.load(folder / f"{role}-ids.npy")) for role in ("fit", "val", "test")]
    assert not any(roles[i] & roles[j] for i, j in ((0, 1), (0, 2), (1, 2)))
    assert f.h.multiply(f.y).nnz == 0
    graph = restricted(walk(x, float(val["alpha"])), x.getnnz(axis=0), float(val["beta"]), 0)
    counts = np.zeros(len(f.sample), int)
    direct = direct_scores(f, graph, [20, 100, 500], counts)
    write_rows(
        RESULTS / "candidate-pool.csv",
        [
            {
                "users": len(counts),
                "catalog": x.shape[1],
                "direct_edges": graph.nnz,
                "direct_density": graph.nnz / (x.shape[1] * (x.shape[1] - 1)),
                "median_candidates": np.median(counts),
                "fewer_than_100": int(np.sum(counts < 100)),
                "fewer_than_500": int(np.sum(counts < 500)),
            }
        ],
    )
    np.save(folder / "events-external-direct.npy", direct.astype(np.float32))
    ev = np.load(folder / "events-gated-audit.npz")
    rows = []
    bootstrap = []
    for comp, base in [
        ("without_indirect_negative", ev["without_indirect_negative"]),
        ("direct_graph", direct),
        ("without_indirect_weights", ev["without_indirect_weights"]),
        ("native", ev["native"]),
    ]:
        for j, k in enumerate((20, 100, 500)):
            multiple = 2 if k == 100 and comp in ("without_indirect_negative", "direct_graph") else 1
            rows.append(
                dict(
                    comparison=f"full_minus_{comp}",
                    k=k,
                    family_size=multiple,
                    **contrast(ev["full"][:, j], base[:, j], multiple),
                )
            )
            if multiple == 2:
                rng = np.random.default_rng(5918)
                delta = ev["full"][:, j] - base[:, j]
                draws = []
                for _ in range(100):
                    indices = rng.integers(len(delta), size=(40, len(delta)))
                    draws.extend(delta[indices].mean(1))
                lo, hi = np.quantile(draws, [0.0125, 0.9875])
                bootstrap.append(
                    {"comparison": f"full_minus_{comp}", "lo": lo, "hi": hi, "draws": 4000}
                )
    write_rows(RESULTS / "external-test.csv", rows)
    write_rows(RESULTS / "external-bootstrap.csv", bootstrap)
    write_rows(RESULTS / "stationarity.csv", [check_weights(folder, "full", ridge) for ridge in RIDGES])
    # Independent full-matrix scoring on the same gate for a real-user subset.
    cfg = next(r for r in read_rows(RESULTS / "choices.csv") if r["family"] == "split")
    idx = np.linspace(0, len(f.sample) - 1, 48).astype(int)
    sample = Fold(*(m[idx] for m in (f.h, f.y, f.dislikes, f.known_dislikes)), idx)
    g = (x.T @ x).tocsr()
    g.data.fill(1)
    allowed = (sample.h @ g).toarray() > 0
    allowed[sample.h.nonzero()] = False
    with components(folder, "full", float(cfg["ridge"]), "p01", sample) as c:
        a, b = float(cfg["a"]), float(cfg["b"])
        s = c.positive + b * c.magnitude + (a - b) * (c.counts @ c.means)
        yi = sample.y.toarray()
        discount = 1 / np.log2(np.arange(100) + 2)
        expected = []
        for row, mask, y in zip(s, allowed, yi):
            order = np.flatnonzero(mask)
            order = order[np.argsort(-row[order], kind="stable")[:100]]
            expected.append(
                (y[order] @ discount[: len(order)]) / discount[: min(100, int(y.sum()))].sum()
            )
        np.testing.assert_allclose(expected, ev["native"][idx, 1], atol=2e-6)
    print("verified external native gate and frozen contrasts", flush=True)
