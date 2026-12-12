"""Verify packed ranking against dense products and the deployment-format decoder."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from alternatives import build
from compact import Encoder
from ranking import Scorer
from scipy import sparse
from serving import Runtime, pack_graph, pack_linear, quantize


def decoded(blob, h):
    n = int(blob["config"][0])
    matrices = {}
    for name in ("base", "octave", "proxy"):
        if name + "_offset" not in blob:
            continue
        offsets = blob[name + "_offset"]
        cols = blob[name + "_item"]
        vals = blob.get(name + "_value")
        if name + "_code" in blob:
            vals = np.repeat(blob[name + "_scale"], np.diff(offsets)) * blob[name + "_code"]
        if vals is None:
            vals = blob["support"][cols]
        mat = sparse.csr_matrix(
            (vals, cols.astype(np.int32), offsets), shape=(len(offsets) - 1, n)
        ).toarray()
        if name + "_group" in blob:
            ids = blob[name + "_group"]
            mat = np.vstack([mat, np.zeros((1, n), np.float32)])[
                np.where(ids == 65535, len(mat), ids)
            ]
        matrices[name] = mat
    p = matrices["base"]
    total = h @ p
    for term in ("proxy", "octave"):
        if term in matrices:
            total += h @ matrices[term]
    pivots = blob["config"][3]
    if pivots >= 0:
        first = h @ p
        if pivots:
            discard = np.argsort(-first, axis=1, kind="stable")[:, pivots:]
            np.put_along_axis(first, discard, 0, axis=1)
        total += blob["second"][0] * (first @ p)
    if "extra" in blob:
        extra = sparse.csr_matrix(
            (blob["extra"], blob["base_item"].astype(np.int32), blob["base_offset"]), shape=(n, n)
        )
        total += (h @ extra).toarray()
    if "degree" in blob:
        codes = blob["degree"]
        d = np.where(codes == 65535, len(blob["reference"]), codes)
        total += h @ np.pad(blob["reference"], ((0, 1), (0, 1)))[d[:, None], d[None, :]]
    if "u" in blob:
        total += (h @ blob["u"]) @ blob["v"]
    return total


def main():
    rng = np.random.default_rng(7019)
    n = 579
    x = sparse.csr_matrix(rng.random((120, n)) < 0.07, dtype=np.float32)
    x.data[x.indices >= n - 10] = 0
    x.eliminate_zeros()
    values = rng.normal(size=(n, n)).astype(np.float32) * 0.01
    values[abs(values) < 0.012] = 0
    np.fill_diagonal(values, 0)
    cold = x.getnnz(axis=0) == 0
    values[cold, :] = values[:, cold] = 0
    sc = Scorer(x, sparse.csr_matrix(values))
    enc = Encoder("toy", x, sc, rng.integers(-1, 4, n))
    h = sparse.csr_matrix(rng.random((36, n)) < 0.03, dtype=np.float32)
    h.data[: h.indptr[1]] = 0
    h.eliminate_zeros()
    degree = rng.random((len(sc.degree), len(sc.degree)), dtype=np.float32) * 0.003
    p = (h @ sc.positive).toarray()
    e = (h[:, sc.warm] @ sc.octave_hist.T).toarray() @ sc.mean
    d = np.zeros_like(p)
    d[:, sc.warm] = ((h[:, sc.warm] @ sc.degree_hist.T).toarray() @ degree)[:, sc.codes]
    eligible = h.toarray() == 0
    with TemporaryDirectory() as folder:
        path = Path(folder) / "test.npz"
        for spec in (
            "full",
            "support:target",
            "group:both:reuse",
            "alt:backoff:positive",
            "prune:rows:0.125",
            "exceptions:backoff:0.25:leave",
            "rank_mask:8",
            "two:32",
            "two:mask",
        ):
            branch = build(enc, spec)
            blob = pack_linear(sc, degree, -1.2, 1.1, 0.8, branch, spec)
            original = p - 1.2 * e + 1.1 * d + 0.8 * branch.score(h)
            np.testing.assert_allclose(decoded(blob, h)[eligible], original[eligible], atol=2e-6)
            for coding in (blob, quantize(blob)):
                model = Runtime(coding)
                model.save(path)
                saved = Runtime.read(path)
                ids, _, _, scores = saved.predict(h, 100, raw=True)
                np.testing.assert_allclose(
                    scores[eligible], decoded(coding, h)[eligible], atol=3e-6
                )
                np.testing.assert_array_equal(
                    np.argsort(-scores, axis=1, kind="stable")[:, :100], ids
                )
                assert np.all(np.isneginf(scores[~eligible]))
    g = Runtime(pack_graph(sc.positive))
    np.testing.assert_allclose(g.predict(h, raw=True)[-1][eligible], p[eligible], atol=1e-7)
    from pivots import Propagation
    from serving import pack_propagation

    for mode, cap in (("hard", 12), ("all", 0), ("soft", 12), ("static", 9), ("single", 0)):
        propagation = Propagation(sc.positive, sc.freq, mode, cap)
        parts = propagation.run(h)
        blob = pack_propagation(sc.positive, sc.freq, mode, cap, 6.0, 24.0)
        expected = parts.first + 6 * parts.second - 24 * parts.prior
        _, _, _, actual = Runtime(blob).predict(h, raw=True)
        np.testing.assert_allclose(actual[eligible], expected[eligible], atol=5e-6)
    shared = build(enc, "group:both:reuse")
    for b, t in ((0.0, 2.0), (1.25, 0.0), (1.25, 1.25), (1.75, -0.75)):
        blob = pack_linear(sc, degree, -2.5, 2.0, b, shared, "group:both:reuse", mask_weight=t)
        _, _, _, actual = Runtime(blob).predict(h, raw=True)
        expected = (
            p - 2.5 * e + 2 * d + b * shared.groups.score(h) + t * (h @ shared.explicit).toarray()
        )
        np.testing.assert_allclose(actual[eligible], expected[eligible], atol=5e-6)
    print(
        "Packed scores, grouped reuse, pivot variants, ties, masks, int8 and stable ranks verified."
    )


if __name__ == "__main__":
    main()
