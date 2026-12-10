"""Gowalla transfer test fixed after the historical-split review."""

import json
from array import array
from hashlib import file_digest
from itertools import product

import numpy as np
from breakdown import top
from data import ART, RESULTS, ROOT, matrix
from graph import restricted, walk
from scipy import sparse
from scoring import Fold, components, load_fold
from study import GRID, families, read_rows, validate, write_rows
from summarize import contrast
from tuning import finalists, refine

NAME = "gowalla"
RIDGES = [32, 128, 256, 512, 2048]


def prepare():
    files = {
        "train.txt": "7244696fdeb23911319cf7b689f2e15a3c4c92549c873a5677b44e3f13cc3e62",
        "test.txt": "099a2a73924e4b754dc6efd730d764f492321b53c38eb93298850c83acf57be3",
    }
    us, it = array("i"), array("i")
    for fn, digest in files.items():
        path = ROOT / "third_party/LightGCN-PyTorch/data/gowalla" / fn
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


def direct_scores(f, graph, ks):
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


def outcome():
    folder = ART / NAME
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    val = read_rows(RESULTS / "walk-choice.csv")[0]
    f = load_fold(folder, "test")
    graph = restricted(walk(x, float(val["alpha"])), x.getnnz(axis=0), float(val["beta"]), 0)
    direct = direct_scores(f, graph, [20, 100, 500])
    np.save(folder / "events-external-direct.npy", direct.astype(np.float32))
    ev = np.load(folder / "events-gated-audit.npz")
    rows = []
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
    write_rows(RESULTS / "external-test.csv", rows)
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
