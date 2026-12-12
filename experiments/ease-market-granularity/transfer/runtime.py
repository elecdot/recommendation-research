"""Resident arrays for geographic rankers. Account for the whole table plus any metadata."""

import ctypes
import os
import subprocess
from functools import cache

import numpy as np
from geo import MODES, bundle, combine, configure, inputs, power, take
from population import HERE, RESULT, WORK
from split import profiles

# isort: split
from common import digest, load
from operating import score_positions
from serving import Runtime, ptr

FIELDS = ("wptr", "wid", "wval", "label", "aptr", "aid", "aval", "source", "dest", "weight", "xyz")
NAMES = (*MODES, *("mix_" + key for key in MODES))


class Prior(ctypes.Structure):
    _fields_ = (
        [(k, ctypes.c_int) for k in ("n", "groups", "kind", "power", "nearest")]
        + [(k, ctypes.c_float) for k in ("coefficient", "penalty", "x_factor", "z_factor", "norm")]
        + [("global_rate", ctypes.c_double), ("radius", ctypes.c_double)]
        + [(k, ctypes.c_void_p) for k in FIELDS]
    )


@cache
def kernel():
    src = HERE / "area.cpp"
    dest = WORK / f"geo-{digest(src)[:16]}.so"
    if not dest.is_file():
        tmp = dest.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(dest)
    fn = ctypes.CDLL(str(dest)).recommend
    fn.argtypes = [
        ctypes.POINTER(Prior),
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


def arrays(b, name):
    key = name.removeprefix("mix_")
    kind = {"area": 1, "regional": 2, "distance": 3}[key]
    data = {}
    n = len(b.d)
    groups, exponent, nearest, global_rate, radius = 0, 0, 0, 0.0, 0.0
    gain, penalty, x_factor, z_factor = 1.0, 0.0, 1.0, 0.0
    if name != key:
        r = load(RESULT / f"mixture-{key}.json")
        gain = r["winner"]["x"]
        penalty = r["winner"]["z"]
        x_factor, z_factor = r["factors"]
        data.update(wptr=b.w.indptr, wid=b.w.indices.astype(np.uint16), wval=b.w.data)
        if penalty:
            global_rate = b.ref.relation[0, 0]
    if global_rate or key == "area":
        data.update(source=b.v.sender, dest=b.v.receiver)
    if key != "distance":
        data["label"] = b.v.codes.astype(np.uint16)
        groups = len(b.v.total)
    if key == "area":
        op = b.v.relation
        data.update(aptr=op.indptr, aid=op.indices.astype(np.uint16), aval=op.data)
    else:
        warm, g, *pars = b.options[key]
        weights = power(b.d, warm, g)
        if key == "regional":
            data["weight"] = weights / np.maximum(1.0, b.v.total[b.v.codes]) ** pars[0]
        else:
            mode, radius, exponent = pars
            nearest = int(mode == "max")
            data.update(weight=weights, xyz=b.xyz)
    data.update(
        integer=np.array([n, groups, kind, exponent, nearest], np.int32),
        scalar=np.array([gain, penalty, x_factor, z_factor, b.scale], np.float32),
        global_values=np.array([global_rate, radius], np.float64),
    )
    return {k: np.ascontiguousarray(v) for k, v in data.items()}


class Geo(Runtime):
    def __init__(self, data):
        self.arrays = data
        self.model = m = Prior()
        m.n, m.groups, m.kind, m.power, m.nearest = map(int, data["integer"])
        m.coefficient, m.penalty, m.x_factor, m.z_factor, m.norm = map(float, data["scalar"])
        m.global_rate, m.radius = map(float, data["global_values"])
        assert m.n == 38048 and m.norm > 0 and m.kind in (1, 2, 3)
        for k in FIELDS:
            v = data.get(k)
            dtype = (
                np.int32
                if k in ("wptr", "aptr")
                else np.uint16
                if k in ("wid", "aid", "label")
                else np.float32
                if k == "wval"
                else np.float64
            )
            if v is not None:
                assert v.dtype == dtype and v.flags.c_contiguous and np.all(np.isfinite(v))
            setattr(m, k, ptr(v))
        if m.kind == 1 or m.global_rate:
            assert len(data["source"]) == len(data["dest"]) == m.n
        if m.kind == 3:
            assert data["xyz"].shape == (m.n, 3) and m.radius > 0
        else:
            assert len(data["label"]) == m.n and np.max(data["label"]) < m.groups
        if m.kind != 1:
            assert len(data["weight"]) == m.n
        for a, i, v, dim in (("wptr", "wid", "wval", m.n), ("aptr", "aid", "aval", m.groups)):
            if a != "aptr" and a not in data or a == "aptr" and m.kind != 1:
                continue
            assert len(data[a]) == dim + 1 and np.min(np.diff(data[a])) >= 0
            assert data[a][-1] == len(data[i]) == len(data[v]) and np.max(data[i]) < dim
        self.fn = kernel()

    def predict(self, h, k=100, raw=False):
        assert h.has_canonical_format and np.all(h.data == 1) and h.shape[1] == self.model.n
        assert (
            0 < k < self.model.n and h.shape[0] > 0 and np.max(h.getnnz(axis=1)) + k <= self.model.n
        )
        columns = np.ascontiguousarray(h.indices, np.uint16)
        offsets = np.ascontiguousarray(h.indptr, np.int32)
        top = np.empty((h.shape[0], k), np.uint16)
        scores = np.empty(h.shape, np.float32) if raw else None
        time = np.empty(len(top), np.float64)
        scratch = self.fn(
            ctypes.byref(self.model),
            len(top),
            ptr(offsets),
            ptr(columns),
            k,
            ptr(top),
            ptr(time),
            ptr(scores),
        )
        return top, time, scratch, scores


def validate():
    b = configure(bundle())
    f = profiles("validation")
    old = load(RESULT / "geography-validation.json")
    for name in NAMES:
        k = name.removeprefix("mix_")
        model = Geo(arrays(b, name))
        ids, _, _, _ = model.predict(f.h)
        score = float(score_positions(ids, f, (100,))[0].mean())
        discrepancy = []
        for h, y in take(f):
            signal = inputs(b, h, k)
            if name != k:
                ref = load(RESULT / f"mixture-{k}.json")
                signal = combine((h @ b.w).toarray(), signal, b.ref.score(h) / b.scale, ref)
            top, _, _, raw = model.predict(h, 100, True)
            np.testing.assert_array_equal(top, np.argsort(-raw, axis=1, kind="stable")[:, :100])
            keep = y != -2
            discrepancy.append(np.max(abs(raw[keep] - signal[keep])))
            np.testing.assert_allclose(raw[keep], signal[keep], atol=2e-6, rtol=3e-5)
        print(name, model.payload(), score - old[name][1], max(discrepancy), flush=True)
        assert abs(score - old[name][1]) < 0.0001


if __name__ == "__main__":
    validate()
