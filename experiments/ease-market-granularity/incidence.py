"""Compare storing an item graph with traversing its two incidence lists at inference."""

import argparse
import ctypes
import os
import subprocess
from functools import cache

import numpy as np
from common import CACHE, HERE, OUT, digest, load, save_json
from context import TASKS, base_data, development
from graph import restricted, walk
from operating import propagation_rules, score_positions
from package_models import prices
from pivots import center_vector
from scipy import sparse
from serving import Runtime, pack_graph, pack_propagation, ptr
from study import write_rows

MATCH = ("graph_walk", "walk_centered_all", "walk_centered_best", "walk_static_centered")
POINTERS = (
    "iptr",
    "users",
    "uptr",
    "items",
    "left",
    "activity",
    "right",
    "diag",
    "prior",
    "rptr",
    "rid",
    "rval",
)


class View(ctypes.Structure):
    _fields_ = (
        [(k, ctypes.c_int) for k in ("n", "m", "mode", "cap")]
        + [("gain", ctypes.c_float), ("norm", ctypes.c_float)]
        + [(k, ctypes.c_void_p) for k in POINTERS]
    )


@cache
def runner():
    src = HERE / "incidence.cpp"
    path = CACHE / f"incidence-{digest(src)[:16]}.so"
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fPIC",
                "-shared",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(path)
    fn = ctypes.CDLL(str(path)).incidence
    fn.argtypes = [
        ctypes.POINTER(View),
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_int,
        *([ctypes.c_void_p] * 4),
    ]
    fn.restype = ctypes.c_uint64
    return fn


class Factorized(Runtime):
    def __init__(self, blob):
        self.arrays = blob
        self.model = v = View()
        v.n, v.m, v.mode, v.cap = map(int, blob["integers"])
        v.gain, v.norm = map(float, blob["scalars"])
        assert 0 < v.n < 65535 and 0 < v.m < 65535 and v.mode in range(4) and v.norm > 0
        for key in POINTERS:
            a = blob.get(key)
            dtype = (
                np.uint16
                if key in ("users", "items", "rid")
                else (
                    np.int32
                    if key.endswith("ptr")
                    else (np.float64 if key == "diag" else np.float32)
                )
            )
            if a is not None:
                assert a.dtype == dtype and np.all(np.isfinite(a)) and a.ndim == 1
            setattr(v, key, ptr(a))
        for name, ids, rows, count in (
            ("iptr", "users", v.n, v.m),
            ("uptr", "items", v.m, v.n),
            ("rptr", "rid", v.n, v.n),
        ):
            if name == "rptr" and v.mode != 3:
                continue
            z = blob[name]
            assert (
                len(z) == rows + 1
                and z[0] == 0
                and z[-1] == len(blob[ids])
                and np.min(np.diff(z)) >= 0
            )
            assert np.max(blob[ids]) < count
        assert (
            all(len(blob[key]) == v.n for key in ("left", "right")) and len(blob["activity"]) == v.m
        )
        assert not v.mode or len(blob["diag"]) == v.n
        if "prior" in blob:
            assert len(blob["prior"]) == v.n
        if v.mode == 3:
            assert len(blob["rid"]) == len(blob["rval"])
        self.fn = runner()

    def predict(self, h, k=100, raw=False, traffic=False):
        assert h.has_canonical_format and h.shape[1] == self.model.n and np.all(h.data == 1)
        assert 0 < k < h.shape[1] and np.max(np.diff(h.indptr)) + k <= h.shape[1]
        p = np.ascontiguousarray(h.indptr, np.int32)
        i = np.ascontiguousarray(h.indices, np.uint16)
        ids = np.empty((len(p) - 1, k), np.uint16)
        timing = np.empty(len(ids), np.float64)
        scores = np.empty(h.shape, np.float32) if raw else None
        traffic_counts = np.zeros((len(ids), 6), np.int64) if traffic else None
        scratch = self.fn(
            ctypes.byref(self.model),
            len(ids),
            ptr(p),
            ptr(i),
            k,
            ptr(ids),
            ptr(timing),
            ptr(scores),
            ptr(traffic_counts),
        )
        result = ids, timing, scratch, scores
        if traffic:
            return (*result, traffic_counts)
        return result


def prefixes(x, left, activity, right, norm, cap):
    pieces = []
    scaled = x.multiply(activity[:, None]).tocsr()
    for a in range(0, len(left), 256):
        stop = min(len(left), a + 256)
        g = (x[:, a:stop].T @ scaled).tocsr()
        g[np.arange(stop - a), np.arange(a, stop)] = 0.0
        g.eliminate_zeros()
        g = g.multiply(left[a:stop, None]).tocsr()
        g.data *= right[g.indices]
        g.data /= np.float32(norm)
        pieces.append(restricted(g, np.ones(len(left)), 0, cap))
    result = sparse.vstack(pieces, format="csr")
    result.sort_indices()
    return result


def encode(x, alpha, beta, rule=None):
    """No precomputed W or reference to EASE is needed to build the packed arrays."""
    m, n = x.shape
    assert m < 65535 and n < 65535 and x.has_canonical_format and np.all(x.data == 1)
    xt = x.T.tocsr()
    freq = x.getnnz(axis=0)
    d = np.maximum(1, freq).astype(np.float32)
    left = d**-alpha
    right = d**-beta
    activity = np.maximum(1, x.getnnz(axis=1)).astype(np.float32) ** -alpha
    blobs = {
        "iptr": xt.indptr.astype(np.int32),
        "users": xt.indices.astype(np.uint16),
        "uptr": x.indptr.astype(np.int32),
        "items": x.indices.astype(np.uint16),
        "left": left,
        "right": right,
        "activity": activity,
    }
    mode = 0
    cap = 0
    lam = 0.0
    scale = 1.0
    if rule is not None:
        mode = {"hard": 1, "all": 2, "static": 3}[rule["mode"]]
        lam, nu, cap = (rule[k] for k in ("lambda", "nu", "count"))
        diag = xt @ activity.astype(float)
        blobs["diag"] = diag
        source = left * (freq / freq.sum())
        prior = (xt @ ((x @ source) * activity) - source * diag) * right
        scale = float(np.float32(prior.sum()))
        assert left.min() * activity.min() * right.min() / scale > 1.0e-12
        if nu:
            blobs["prior"] = -np.float32(nu) * (prior / scale).astype(np.float32)
        if mode == 3:
            split = prefixes(x, left, activity, right, scale, cap)
            blobs.update(
                rptr=split.indptr.astype(np.int32),
                rid=split.indices.astype(np.uint16),
                rval=split.data.astype(np.float32),
            )
    return blobs | {
        "integers": np.array([n, m, mode, cap], np.int32),
        "scalars": np.array([lam, scale], np.float32),
    }


def path(name, label):
    return CACHE / name / "packed" / f"incidence-{label}.npz"


def collect(name):
    root = OUT / name
    x, _ = base_data(name)
    graph = load(root / "chosen-graphs.json")["walk"]
    assert graph["limit"] == 0
    validation = development(name, "validation")
    relays = propagation_rules(name)
    rows = []
    for label in MATCH:
        rule = relays.get(label)
        model = Factorized(encode(x, graph["alpha"], graph["penalty"], rule))
        dst = path(name, label)
        model.save(dst)
        new = Factorized.read(dst)
        ids, _, scratch, _, reads = new.predict(validation.h, 100, traffic=True)
        approx = score_positions(ids, validation, (100,))[0][:, 0]
        original = Runtime.read(dst.parent / f"{label}.npz")
        old_ids = original.predict(validation.h, 100)[0]
        old = score_positions(old_ids, validation, (100,))[0][:, 0]
        np.testing.assert_allclose(
            old.mean(), load(prices(name, label))["valid_ndcg100"], rtol=0, atol=1.0e-15
        )
        max_gap = 0.0
        for a in range(0, 128, 32):
            v = validation.h[a : a + 32]
            raw = new.predict(v, 100, raw=True)[-1]
            target = original.predict(v, 100, raw=True)[-1]
            assert np.array_equal(np.isfinite(raw), np.isfinite(target))
            keep = np.isfinite(raw)
            max_gap = max(max_gap, float(np.max(np.abs(raw[keep] - target[keep]))))
        full_match = 0
        if rule and rule["mode"] == "static":
            g = original.arrays
            b = model.arrays
            n = x.shape[1]
            all_edges = sparse.csr_matrix(
                (g["base_value"], g["base_item"].astype(np.int32), g["base_offset"]), shape=(n, n)
            )
            expected = restricted(all_edges, np.ones(n), 0, rule["count"])
            actual = sparse.csr_matrix(
                (b["rval"], b["rid"].astype(np.int32), b["rptr"]), shape=(n, n)
            )
            full_match = (expected.sign() != actual.sign()).nnz
        rec = dict(
            label=label,
            alpha=graph["alpha"],
            beta=graph["penalty"],
            size=model.payload(),
            file_bytes=dst.stat().st_size,
            scratch_bytes=int(scratch),
            sha256=digest(dst),
            original=old.mean(),
            incidence=approx.mean(),
            gap=(approx - old).mean(),
            same_id_fraction=float((old_ids == ids).mean()),
            same_ndcg=float((old == approx).mean()),
            max_raw_gap_128=max_gap,
            prefix_difference=full_match,
            **dict(
                zip(
                    ["read_in", "read_out", "second_in", "second_out", "pivots", "prefix_edges"],
                    reads.mean(0),
                )
            ),
        )
        rows.append(rec)
        print(
            name,
            label,
            model.payload(),
            max_gap,
            rec["gap"],
            rec["same_id_fraction"],
            full_match,
            flush=True,
        )
    write_rows(root / "incidence.csv", rows)
    save_json(root / "incidence.json", {r["label"]: r for r in rows})


def check():
    rng = np.random.default_rng(661190)
    n = 629
    x = sparse.csr_matrix(rng.random((413, n)) < 0.025, dtype=np.float32)
    x.data[x.indices > n - 10] = 0
    x.eliminate_zeros()
    h = sparse.csr_matrix(rng.random((49, n)) < 0.025, dtype=np.float32)
    h.data[: h.indptr[1]] = 0
    h.eliminate_zeros()
    alpha, beta = 0.5, 0.1875
    raw = restricted(walk(x, alpha), x.getnnz(axis=0), beta, 0)
    for mode, T in (("raw", 0), ("hard", 17), ("all", 0), ("static", 8)):
        rule = None if mode == "raw" else {"mode": mode, "count": T, "lambda": 1.25, "nu": 2.25}
        a = Factorized(encode(x, alpha, beta, rule))
        op = raw.copy()
        ref = pack_graph(op)
        if rule is not None:
            op.data /= np.float32(center_vector(op, x.getnnz(axis=0)).sum(dtype=float))
            ref = pack_propagation(op, x.getnnz(axis=0), mode, T, 1.25, 2.25)
        ids, _, _, scores, edges = a.predict(h, 100, True, True)
        y = Runtime(ref).predict(h, 100, True)[-1]
        np.testing.assert_array_equal(np.argsort(-scores, axis=1, kind="stable")[:, :100], ids)
        assert (edges[0] == 0).all() and (ids[0] == np.arange(100)).all()
        if mode != "hard":
            np.testing.assert_allclose(scores, y, rtol=1.0e-5, atol=2e-6)
        else:
            # Distinct float accumulation can break a pivot tie. Check the same pivot set.
            initial = Factorized(
                encode(x, alpha, beta, {"mode": "all", "count": 0, "lambda": 0.0, "nu": 0.0})
            )
            unmasked = initial.predict(h, 100, True)[-1]
            p = (h @ op).toarray()
            p[h.nonzero()] = 0
            mask = h.toarray() == 0
            np.testing.assert_allclose(unmasked[mask], p[mask], rtol=2e-6, atol=2e-7)
            gaps = np.abs(y[mask] - scores[mask])
            assert np.median(gaps) < 1.0e-7
    print("Incidence traversal checked against direct matrix scores and exhaustive sorting.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", nargs="+", choices=(*TASKS, "check"))
    for name in parser.parse_args().platform:
        check() if name == "check" else collect(name)
