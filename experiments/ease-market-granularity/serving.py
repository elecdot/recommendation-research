"""Compile fixed rankers into packed arrays and call the same CPU scorer on every method."""

import ctypes
import itertools
import os
import subprocess
from functools import cache

import numpy as np
from alternatives import SecondStep
from common import CACHE, HERE, digest
from scipy import sparse


class MatrixView(ctypes.Structure):
    _fields_ = [(k, ctypes.c_void_p) for k in ("offset", "item", "value", "code", "scale", "group")]


class ModelView(ctypes.Structure):
    _fields_ = (
        [(k, ctypes.c_int) for k in ("items", "classes", "rank", "pivots", "strategy")]
        + [
            ("second", ctypes.c_float),
            ("base", MatrixView),
            ("octave", MatrixView),
            ("proxy", MatrixView),
        ]
        + [
            (k, ctypes.c_void_p)
            for k in ("degree", "reference", "u", "v", "support", "extra", "bias", "pivot_prior")
        ]
    )


@cache
def engine():
    src = HERE / "serve.cpp"
    path = CACHE / f"serve-{digest(src)[:16]}.so"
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
    fn = ctypes.CDLL(str(path)).serve
    fn.argtypes = [
        ctypes.POINTER(ModelView),
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_void_p,
    ]
    fn.restype = ctypes.c_uint64
    return fn


def compact_codes(values):
    assert np.all((-1 <= values) & (values < 65535))
    return np.asarray(values, dtype=np.uint16, order="C")


def pack_sparse(blob, name, matrix, groups=None, no_values=False):
    if matrix is None:
        return
    assert matrix.shape[1] == blob["config"][0] and matrix.shape[0] < 65535
    m = matrix.tocsr()
    m.sort_indices()
    assert m.has_canonical_format and m.nnz < 2**31
    blob[name + "_offset"] = np.ascontiguousarray(m.indptr, np.int32)
    blob[name + "_item"] = np.ascontiguousarray(m.indices, np.uint16)
    if not no_values:
        blob[name + "_value"] = np.ascontiguousarray(m.data, np.float32)
    if groups is not None:
        assert groups.max() < m.shape[0]
        blob[name + "_group"] = compact_codes(groups)


def structure(n):
    assert 0 < n < 65535
    return {"config": np.array([n, 0, 0, -1, 0], np.int32), "second": np.zeros(1, np.float32)}


def pack_graph(matrix):
    obj = structure(matrix.shape[0])
    pack_sparse(obj, "base", matrix)
    return obj


def pack_propagation(operator, freq, mode, cap, lam, nu):
    """One stored matrix even when both passes consume it."""
    from pivots import center_vector

    assert operator.nnz == 0 or np.min(operator.data) >= 0
    obj = pack_graph(operator)
    if lam == nu == 0:
        return obj
    obj["config"][3] = cap
    obj["config"][4] = {"hard": 1, "all": 1, "soft": 2, "static": 3, "single": 4}[mode]
    obj["second"][0] = lam
    if nu:
        obj["pivot_prior"] = -np.float32(nu) * center_vector(operator, freq)
    if mode == "static":
        # Reorder each row once. Reading its prefix implements static truncation.
        cols = obj["base_item"].copy()
        vals = obj["base_value"].copy()
        ptrs = obj["base_offset"]
        for i, j in itertools.pairwise(ptrs):
            order = np.argsort(-vals[i:j], kind="stable")
            cols[i:j] = cols[i:j][order]
            vals[i:j] = vals[i:j][order]
        obj["base_item"] = cols
        obj["base_value"] = vals
    return obj


def pack_linear(sc, degree, a, c, b, branch, spec, *, mask_weight=None):
    """Compile p + a*e + c*D + b*X. c already includes any −b from centering."""
    if mask_weight is not None and (branch.explicit is None or branch.groups is None):
        raise ValueError(
            "An independent correction needs both the shared table and its masked values."
        )
    blob = structure(len(sc.freq))
    base = sc.positive
    if a != 0:
        groups = np.full(len(sc.freq), -1, int)
        groups[sc.warm] = np.floor(np.log2(sc.freq[sc.warm])).astype(int)
        pack_sparse(blob, "octave", sparse.csr_matrix(sc.mean * np.float32(a)), groups)
    if c != 0:
        labels = np.full(len(sc.freq), -1, int)
        labels[sc.warm] = sc.codes
        blob["degree"] = compact_codes(labels)
        blob["reference"] = np.ascontiguousarray(degree, np.float32) * np.float32(c)
        blob["config"][1] = len(degree)
    if b != 0 and isinstance(branch, SecondStep):
        blob["config"][3] = branch.pivots
        blob["second"][0] = b
        assert branch.operator is sc.positive
        if branch.correction is not None:
            # Retain a second value at an existing positive slot; P itself is used twice.
            coo = base.tocoo(copy=False)
            blob["extra"] = np.asarray(branch.correction[coo.row, coo.col]).ravel().astype(
                np.float32
            ) * np.float32(b)
    elif b != 0 and spec.startswith("support:"):
        support = branch.explicit
        pack_sparse(blob, "proxy", support, no_values=True)
        values = np.zeros(len(sc.freq), np.float32)
        values[support.indices] = support.data
        assert np.all(values[support.indices] == support.data)
        blob["support"] = values * np.float32(b)
    elif b != 0 or (mask_weight is not None and mask_weight != 0):
        weight = b if mask_weight is None else mask_weight
        if branch.explicit is not None and weight:
            base = (base + np.float32(weight) * branch.explicit).tocsr()
            base.eliminate_zeros()
        if branch.groups is not None and b:
            assert not branch.groups.target_groups
            pack_sparse(blob, "proxy", branch.groups.table * np.float32(b), branch.groups.codes)
        if branch.factors is not None and b:
            left, right = branch.factors
            blob["config"][2] = left.shape[1]
            blob["u"] = np.ascontiguousarray(left, np.float32)
            blob["v"] = np.ascontiguousarray(right, np.float32) * np.float32(b)
    pack_sparse(blob, "base", base)
    return blob


def quantize(blob):
    """Independent symmetric int8 scale per stored sparse row, signed values."""
    if blob["config"][4] == 3:
        raise ValueError("Static row prefixes require the original float32 order.")
    out = blob.copy()
    for name in ("base", "octave", "proxy"):
        if name + "_value" not in blob:
            continue
        values = out.pop(name + "_value")
        offsets = blob[name + "_offset"]
        rows = np.flatnonzero(np.diff(offsets))
        scales = np.ones(len(offsets) - 1, np.float32)
        if len(rows):
            maximum = np.maximum.reduceat(np.abs(values), offsets[rows])
            scales[rows] = np.where(maximum > 0, maximum / 127.0, 1.0)
        out[name + "_scale"] = scales
        out[name + "_code"] = (
            np.rint(values / np.repeat(scales, np.diff(offsets))).clip(-127, 127).astype(np.int8)
        )
    return out


def ptr(arr):
    if arr is None:
        return None
    assert arr.flags.c_contiguous
    return arr.ctypes.data


class Runtime:
    def __init__(self, blob):
        self.arrays = blob
        self.model = ModelView()
        m = self.model
        m.items, m.classes, m.rank, m.pivots, m.strategy = map(int, blob["config"])
        m.second = blob["second"][0]
        assert m.items < 65535 and m.rank >= 0
        for name in ("base", "octave", "proxy"):
            offsets = blob.get(name + "_offset")
            if offsets is None:
                continue
            cols = blob[name + "_item"]
            assert (
                offsets.dtype == np.int32 and offsets[-1] == len(cols) and cols.dtype == np.uint16
            )
            assert offsets[0] == 0 and np.all(np.diff(offsets) >= 0) and np.all(cols < m.items)
            codes = blob.get(name + "_group")
            if codes is None:
                assert len(offsets) == m.items + 1
            else:
                assert codes.shape == (m.items,) and codes.dtype == np.uint16
                assert np.all((codes == 65535) | (codes < len(offsets) - 1))
            if name + "_code" in blob:
                assert blob[name + "_code"].dtype == np.int8 and len(blob[name + "_code"]) == len(
                    cols
                )
                assert len(blob[name + "_scale"]) == len(offsets) - 1
            elif name != "proxy" or "support" not in blob:
                assert len(blob[name + "_value"]) == len(cols)
            row = getattr(m, name)
            for key, _ in MatrixView._fields_:
                setattr(row, key, ptr(blob.get(name + "_" + key)))
        for key in ("degree", "reference", "u", "v", "support", "extra", "bias", "pivot_prior"):
            setattr(m, key, ptr(blob.get(key)))
        if m.classes:
            assert blob["reference"].shape == (m.classes, m.classes)
            assert blob["degree"].shape == (m.items,) and np.all(
                (blob["degree"] == 65535) | (blob["degree"] < m.classes)
            )
        if m.rank:
            assert blob["u"].shape == (m.items, m.rank) and blob["v"].shape == (m.rank, m.items)
        for key, arr in blob.items():
            if key in ("degree",) or key.endswith(("_group", "_item")):
                assert arr.dtype == np.uint16
            elif key == "config" or key.endswith("_offset"):
                assert arr.dtype == np.int32
            elif key.endswith("_code"):
                assert arr.dtype == np.int8
            else:
                assert arr.dtype == np.float32 and np.all(np.isfinite(arr))
        if "extra" in blob:
            assert len(blob["extra"]) == len(blob["base_item"])
        if "support" in blob:
            assert len(blob["support"]) == m.items
        if "pivot_prior" in blob:
            assert len(blob["pivot_prior"]) == m.items
        if m.strategy == 3:
            assert "base_value" in blob
        self.fn = engine()

    @classmethod
    def read(cls, path):
        with np.load(path) as source:
            return cls(dict(source))

    def predict(self, h, k=100, raw=False):
        assert h.has_canonical_format and h.shape[1] == self.model.items and np.all(h.data == 1)
        assert (
            0 < k < self.model.items
            and h.shape[0] > 0
            and np.max(np.diff(h.indptr)) + k <= self.model.items
        )
        offsets = np.ascontiguousarray(h.indptr, np.int32)
        items = np.ascontiguousarray(h.indices, np.uint16)
        ids = np.empty((h.shape[0], k), np.uint16)
        times = np.empty(h.shape[0], np.float64)
        scores = np.empty(h.shape, np.float32) if raw else None
        scratch = self.fn(
            ctypes.byref(self.model),
            len(ids),
            ptr(offsets),
            ptr(items),
            k,
            ptr(ids),
            ptr(times),
            ptr(scores),
        )
        return ids, times, scratch, scores

    def payload(self):
        return sum(a.nbytes for a in self.arrays.values())

    def save(self, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".partial.npz")
        np.savez(tmp, **self.arrays)
        tmp.replace(path)
