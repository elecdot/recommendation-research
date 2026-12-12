"""Single-table query expansion, with independent mass and propagation coefficients."""

from dataclasses import dataclass

import numpy as np
from common import CACHE, OUT, digest, load
from graph import restricted
from scipy import sparse

T_VALUES = (8, 16, 32, 64, 128, 256, 512, 1024)
STATIC_VALUES = (4, 8, 16, 32, 64, 128)


def center_vector(matrix, freq):
    return np.asarray(matrix.T @ freq.astype(float) / freq.sum(), np.float32)


def get_operator(ctx, kind):
    if kind == "ease":
        return ctx.sc.positive
    folder = CACHE / ctx.name / "whole"
    path = folder / f"{kind}.npz"
    record = load(OUT / ctx.name / "chosen-graphs.json")[kind]
    assert digest(path) == record["sha256"]
    operator = sparse.load_npz(path).tocsr()
    # A constant normalization makes the two-hop coefficient comparable across graph scales.
    factor = float(center_vector(operator, ctx.sc.freq).sum(dtype=float))
    assert factor > 0
    operator.data /= np.float32(factor)
    return operator


def sorted_pivots(first, h, cap, mode, seed=817911):
    """Select only nonzero first scores, resolving ties by column ID before aggregation."""
    if mode == "all":
        return first
    result = first.copy()
    result.sort_indices()
    for i, (start, end) in enumerate(zip(result.indptr[:-1], result.indptr[1:])):
        if start == end:
            continue
        cols = result.indices[start:end]
        scores = result.data[start:end]
        seen = h.indices[h.indptr[i] : h.indptr[i + 1]]
        candidates = np.arange(len(scores))
        if mode in ("refill", "seen"):
            known = np.isin(cols, seen)
            candidates = candidates[~known if mode == "refill" else known]
        order = candidates[np.argsort(-scores[candidates], kind="stable")]
        top = order[:cap]
        if mode == "random":
            rng = np.random.default_rng(seed + i)
            mass = scores[top].sum(dtype=float)
            top = rng.choice(order, len(top), False)
            val = scores[top].copy()
            val *= mass / val.sum(dtype=float)
        elif mode == "mass_all":
            scores *= scores[top].sum(dtype=float) / scores.sum(dtype=float)
            continue
        else:
            if mode == "drop":
                top = top[~np.isin(cols[top], seen)]
            val = scores[top].copy()
            if mode == "soft" and len(order) > cap:
                val -= scores[order[cap]]
            elif mode == "uniform":
                val.fill(val.mean(dtype=float))
            elif mode == "square":
                mass = val.sum(dtype=float)
                val **= 2
                val *= mass / val.sum(dtype=float)
            elif mode == "unit":
                val /= val.sum(dtype=float)
        scores.fill(0)
        scores[top] = val
    result.eliminate_zeros()
    return result


@dataclass
class Passes:
    first: np.ndarray
    second: np.ndarray
    prior: np.ndarray
    mass: np.ndarray
    visits: np.ndarray
    work: np.ndarray
    known: np.ndarray
    first_mass: np.ndarray


class Propagation:
    def __init__(self, operator, freq, mode, cap):
        self.operator = operator
        self.mode = mode
        self.cap = int(cap)
        self.expected = center_vector(operator, freq)
        self.popularity = (freq / freq.sum()).astype(np.float32)
        self.lengths = np.diff(operator.indptr).astype(np.int64)
        if mode == "static":
            self.fixed = restricted(operator, freq, 0, self.cap)
        elif mode == "landmark":
            squares = operator.power(2)
            strength = np.asarray(squares.sum(0)).ravel() * np.asarray(squares.sum(1)).ravel()
            self.fixed = np.zeros(len(freq), np.float32)
            self.fixed[np.argsort(-strength, kind="stable")[: self.cap]] = 1

    def run(self, h, offset=0):
        p = (h @ self.operator).tocsr()
        p.eliminate_zeros()
        p.sort_indices()
        if self.mode == "static":
            v = (h @ self.fixed).tocsr()
        elif self.mode == "landmark":
            v = p.multiply(self.fixed).tocsr()
            v.eliminate_zeros()
        elif self.mode == "single":
            v = p
        else:
            v = sorted_pivots(p, h, self.cap, self.mode, 817911 + offset)
        v.sort_indices()
        y = (
            (v @ self.operator).toarray(order="C")
            if self.mode != "single"
            else np.zeros(p.shape, np.float32)
        )
        mass = np.asarray(v.sum(axis=1)).ravel()
        background = mass[:, None] * self.expected
        reads = np.asarray(v.astype(bool) @ self.lengths).ravel()
        shared = v.multiply(h).getnnz(axis=1)
        return Passes(
            p.toarray(order="C"),
            y,
            background,
            mass,
            v.getnnz(axis=1),
            reads,
            shared,
            np.asarray(p.sum(axis=1)).ravel(),
        )


def configurations(kind):
    for cap in T_VALUES:
        yield "hard", cap
    yield "all", 0
    yield "single", 0
    if kind == "ease":
        for cap in STATIC_VALUES:
            yield "static", cap
        for label in (
            "soft",
            "mass_all",
            "refill",
            "drop",
            "seen",
            "uniform",
            "unit",
            "square",
            "random",
            "landmark",
        ):
            yield label, 128


def check():
    rng = np.random.default_rng(1905)
    h = sparse.csr_matrix(rng.random((23, 103)) < 0.09, dtype=np.float32)
    values = rng.integers(0, 4, (103, 103)).astype(np.float32)
    values[values == 2] = 0
    np.fill_diagonal(values, 0)
    op = sparse.csr_matrix(values)
    f = rng.integers(1, 20, 103)
    for mode in (
        "hard",
        "all",
        "soft",
        "uniform",
        "static",
        "refill",
        "drop",
        "square",
        "mass_all",
        "landmark",
    ):
        inst = Propagation(op, f, mode, 12)
        r = inst.run(h)
        x = h.toarray()
        p = x @ values
        q = p.copy()
        if mode == "static":
            w = values.copy()
            np.put_along_axis(w, np.argsort(-w, axis=1, kind="stable")[:, 12:], 0, axis=1)
            q = x @ w
        elif mode == "landmark":
            q *= inst.fixed
        elif mode != "all":
            if mode == "refill":
                q[x > 0] = 0
            order = np.argsort(-q, axis=1, kind="stable")
            threshold = np.take_along_axis(q, order[:, 12:13], axis=1)
            np.put_along_axis(q, order[:, 12:], 0, axis=1)
            if mode == "drop":
                q[x > 0] = 0
            elif mode == "soft":
                q = np.maximum(q - threshold, 0)
            elif mode == "uniform":
                q = (q > 0) * q.sum(1)[:, None] / np.maximum((q > 0).sum(1)[:, None], 1)
            elif mode == "mass_all":
                q = p * q.sum(1)[:, None] / np.maximum(p.sum(1)[:, None], 1)
            elif mode == "square":
                q = q**2 * q.sum(1)[:, None] / np.maximum((q**2).sum(1)[:, None], 1)
        np.testing.assert_allclose(r.second, q @ values, rtol=2e-6, atol=1e-6)
        np.testing.assert_allclose(
            r.prior, q.sum(1)[:, None] * (f @ values / f.sum()), rtol=2e-6, atol=1e-6
        )
    print(
        "Pivot order, row caps, eligible intermediate items and centered scores match dense products."
    )


if __name__ == "__main__":
    check()
