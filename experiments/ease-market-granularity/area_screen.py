"""Development-only test of a market-conditioned expected walk and simple regional popularity."""

import argparse
from itertools import permutations, product

import numpy as np
from arms import permute_markets
from common import OUT
from context import TASKS, context, development
from metrics import grid_kernel, rank
from pivots import get_operator
from range_rank import block, plan
from scipy import sparse
from study import write_rows


def membership(labels):
    codes = np.unique(labels, return_inverse=True)[1].astype(np.int32)
    one = sparse.csr_matrix(
        (np.ones(len(codes)), (np.arange(len(codes)), codes)),
        shape=(len(codes), int(codes.max()) + 1),
    )
    return codes, one


class Average:
    def __init__(self, x, groups, alpha, beta):
        self.codes, self.assignment = membership(groups)
        counts = x @ self.assignment
        lengths = x.getnnz(axis=1)
        freq = x.getnnz(axis=0).astype(float)
        mass = np.asarray(counts.sum(0)).ravel()
        a = lengths.astype(float) ** (-alpha)
        gram = (counts.T @ counts.multiply(a[:, None])).toarray()
        ix = np.diag_indices_from(gram)
        gram[ix] -= counts.T @ a
        np.maximum(gram, 0, out=gram)
        pairs = mass[:, None] * mass[None, :]
        pairs[ix] -= mass
        rate = np.divide(gram, pairs, out=np.zeros_like(gram), where=pairs > 0)
        self.relation = sparse.csr_matrix(rate)
        self.sender = np.maximum(freq, 1) ** (1.0 - alpha) * (freq > 0)
        self.receiver = np.maximum(freq, 1) ** (1.0 - beta) * (freq > 0)
        self.total = mass

    def score(self, h):
        inputs = h.multiply(self.sender) @ self.assignment
        return np.ascontiguousarray(
            (inputs @ self.relation).toarray()[:, self.codes] * self.receiver, np.float32
        )


def family(ctx, key):
    from common import load

    info = load(OUT / ctx.name / "chosen-graphs.json")["walk"]
    a, b = info["alpha"], info["penalty"]
    x = ctx.encoder.x
    freq = ctx.sc.freq
    w = get_operator(ctx, "walk")
    # Match the same normalizing constant as in the propagation experiments.
    from graph import restricted, walk
    from pivots import center_vector

    raw = restricted(walk(x, a), freq, b, 0)
    scale = np.float32(center_vector(raw, freq).sum(dtype=float))
    np.testing.assert_array_equal(w.indptr, raw.indptr)
    np.testing.assert_array_equal(w.indices, raw.indices)
    np.testing.assert_array_equal(w.data, raw.data / scale)
    groups = ctx.market if key == "market" else ctx.encoder.labels("visits-64")
    if key == "permuted":
        groups = permute_markets(ctx.market, freq, 555930)
    avg = Average(x, groups, a, b)
    base = Average(x, np.zeros_like(groups), a, b)
    return w, avg, base, scale


def simple(ctx, f, avg, grid):
    history = (f.h @ avg.assignment).toarray()
    degree = ctx.sc.freq.astype(float)
    quantity = np.maximum(1, avg.total[avg.codes])
    candidate = [(degree**g / quantity**t).astype(np.float32) for g, t in grid]
    scores = []
    for i in range(0, len(f.sample), 64):
        end = min(i + 64, len(f.sample))
        y = f.labels(i, end)
        weights = history[i:end, avg.codes].astype(np.float32)
        scores.append(np.column_stack([rank(weights * v, y, (100,))[:, 0] for v in candidate]))
    return np.concatenate(scores).mean(0)


def evaluate(maps, f, grid):
    w, avg, base, scale = maps
    params = plan([(a, 0.0, b) for a, b in grid])
    values = []
    standalone = []
    for start in range(0, len(f.sample), 32):
        end = min(start + 32, len(f.sample))
        h = f.h[start:end]
        y = f.labels(start, end)
        p = (h @ w).toarray(order="C")
        v = avg.score(h) / scale
        d = base.score(h) / scale
        standalone.append(rank(v, y, (100,))[:, 0])
        values.append(block(grid_kernel(), params, (p, v, v, -d, y), (100,), False)[0][:, :, 0])
    return np.concatenate(values).mean(0), np.concatenate(standalone).mean()


def test(name):
    ctx = context(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    n, m = len(screen.sample), len(valid.sample)
    rows = []
    for key in ("market", "clusters", "permuted"):
        maps = family(ctx, key)

        def tabulate(kind, grid, a, b, group=key):
            for k, u in zip(grid, a):
                v = b.get(k)
                rows.append(
                    {
                        "group": group,
                        "kind": kind,
                        "x": k[0],
                        "y": k[1],
                        "screen": u,
                        "validation": v if v is not None else "",
                        "pooled": (n * u + m * v) / (n + m) if v is not None else "",
                    }
                )

        # These controls never use held-out targets in the calculation of scores.
        grid = list(product((0.25, 0.5, 0.75, 1.0, 1.5, 2.0), (0.0, 0.25, 0.5, 0.75, 1.0, 1.5)))
        s = simple(ctx, screen, maps[1], grid)
        v = simple(ctx, valid, maps[1], grid)
        tabulate("local_popularity", grid, s, dict(zip(grid, v)))
        points = (
            -2.0,
            -1.0,
            -0.5,
            -0.25,
            -0.125,
            -0.0625,
            0.0,
            0.03125,
            0.0625,
            0.125,
            0.25,
            0.5,
            1.0,
            2.0,
            4.0,
            8.0,
            16.0,
            32.0,
        )
        grid = sorted(set(product(points, points)) | {(a, a) for a in points})
        first, only = evaluate(maps, screen, grid)
        scores = dict(zip(grid, first))
        top = {(0.0, 0.0)}
        for restrict in (
            lambda a, b: True,
            lambda a, b: a == 0,
            lambda a, b: b == 0,
            lambda a, b: a == b,
        ):
            seq = sorted(
                (r for r in grid if restrict(*r)), key=lambda r: (-scores[r], abs(r[0]) + abs(r[1]))
            )
            top.update(seq[:4])
        top = sorted(top)
        other, ref = evaluate(maps, valid, top)
        tabulate("area_addition", grid, first, dict(zip(top, other)))
        tabulate("area_alone", [(1.0, 0.0)], [only], {(1.0, 0.0): ref})
        summary = {}
        for term, filter_ in (
            ("direct", lambda r: r["kind"] == "area_addition" and r["x"] == r["y"] == 0.0),
            ("global", lambda r: r["kind"] == "area_addition" and r["x"] == 0.0),
            ("same", lambda r: r["kind"] == "local_popularity"),
            ("area", lambda r: r["kind"] == "area_alone"),
            ("best", lambda r: r["kind"] == "area_addition"),
        ):
            best = max(
                (r for r in rows if r["group"] == key and filter_(r) and r["pooled"] != ""),
                key=lambda r: r["pooled"],
            )
            summary[term] = (best["x"], best["y"], round(best["pooled"], 7))
        print(name, key, summary, flush=True)
    write_rows(OUT / name / "area-screen.csv", rows)


def check():
    x = np.array([[1, 0, 1, 0], [1, 1, 0, 1], [0, 1, 0, 1]], dtype=np.float32)
    labels = np.array([0, 0, 1, 1])
    a, b = 0.5, 0.1875
    estimate = Average(sparse.csr_matrix(x), labels, a, b)
    predicted = estimate.score(sparse.eye(4, format="csr"))
    np.fill_diagonal(predicted, 0)
    d = x.sum(0).astype(float)
    length = x.sum(1).astype(float)
    obs = []
    for l1, l2 in product(permutations([0, 0, 1, 1]), permutations([2, 3, 3])):
        fake = np.zeros_like(x, dtype=float)
        np.add.at(fake, ([0, 1, 1, 2], l1), 1.0)
        np.add.at(fake, ([0, 1, 2], l2), 1.0)
        w = (fake.T * length**-a) @ fake
        np.fill_diagonal(w, 0.0)
        obs.append(w * d[:, None] ** -a * d[None, :] ** -b)
    np.testing.assert_allclose(predicted, np.mean(obs, 0), atol=1.0e-6)
    print("Expected walk matches exhaustive repeated-stub assignments.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="+", choices=(*TASKS, "check"))
    for name in p.parse_args().names:
        check() if name == "check" else test(name)
