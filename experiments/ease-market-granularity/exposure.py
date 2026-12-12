"""Conditional label projection on eligible items and exact expected utility across ties."""

import ctypes
import os
import subprocess
from functools import cache

import numpy as np
from common import CACHE, HERE, digest

NAMES = (
    "actual",
    "mapped_split",
    "market",
    "degree",
    "joint",
    "octave",
    "coarse",
    "mapped_within",
    "within_eight",
    "singleton_utility",
    "coarse_within_eight",
)
ORDERS = ("id", "average")


@cache
def engine():
    src = HERE / "exposure.cpp"
    path = CACHE / f"exposure-{digest(src)[:16]}.so"
    if not path.is_file():
        path.parent.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-fopenmp",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(path)
    fn = ctypes.CDLL(str(path)).gains
    fn.argtypes = [ctypes.c_int] * 4 + [ctypes.c_void_p] * 6
    fn.restype = None
    return fn


class Projector:
    def __init__(self, market, freq):
        self.located = (market >= 0).astype(np.int8)
        octave = np.where(freq > 0, 1 + np.floor(np.log2(np.maximum(1, freq))), 0).astype(np.int32)
        self.groups = (
            self.located,
            market,
            freq,
            np.column_stack((market, freq)),
            octave,
            np.column_stack((market, octave)),
        )
        codes = []
        sizes = []
        for group in self.groups:
            _, ids, count = np.unique(group, axis=0, return_inverse=True, return_counts=True)
            codes.append(ids + len(sizes))
            sizes.extend(count)
        self.codes = np.ascontiguousarray(np.column_stack(codes), np.int32)
        self.totals = np.array(sizes, np.int32)
        assert self.codes.max() == len(sizes) - 1 and self.codes.shape == (len(freq), 6)

    def score(self, scores, labels, k=100):
        x = np.ascontiguousarray(scores, np.float32)
        y = np.ascontiguousarray(labels, np.int8)
        assert x.shape == y.shape and x.shape[1] == len(self.codes)
        assert k > 0 and np.min((y != -2).sum(axis=1)) >= k and np.all((y == 1).any(axis=1))
        assert np.isfinite(x[y != -2]).all()
        out = np.empty((len(x), 2, len(NAMES)))
        engine()(
            *x.shape,
            len(self.totals),
            k,
            *(a.ctypes.data for a in (self.codes, self.totals, self.located, y, x, out)),
        )
        return out


def pieces(v):
    raw, known, market, degree, joint, octave, coarse, mapped, eight, single, oct_eight = v.T
    return {
        "total": raw,
        "known_positions": known,
        "known_market": market - known,
        "markets_all": market,
        "within_market": raw - market,
        "degree_within_market": joint - market,
        "degree_first": degree,
        "market_within_degree": joint - degree,
        "market_average": (market + joint - degree) / 2,
        "degree_average": (degree + joint - market) / 2,
        "joint": joint,
        "within_joint": raw - joint,
        "mapped_residual": mapped,
        "unknown_residual": raw - joint - mapped,
        "within_joint_ge8": eight,
        "singleton_utility": single,
        "octave": octave,
        "market_octave": coarse,
        "within_market_octave": raw - coarse,
        "within_market_octave_ge8": oct_eight,
    }


def check():
    from metrics import rank

    rng = np.random.default_rng(701190)
    n = 103
    projector = Projector(rng.integers(-1, 4, n), rng.integers(0, 5, n))
    for k in (1, 10, 50):
        for tied in (True, False):
            scores = rng.integers(-1, 2, (27, n)) if tied else rng.normal(size=(27, n))
            scores = scores.astype(np.float32)
            scores[0] = 0
            y = rng.choice(np.array([-2, 0, 1], np.int8), size=scores.shape, p=[0.15, 0.65, 0.20])
            y[:, 0] = 1
            out = projector.score(scores, y, k)
            np.testing.assert_allclose(
                rank(scores, y, (k,))[:, 0], out[:, 0, 0], atol=3e-14, rtol=0
            )
            for u, row in enumerate(y):
                ids = np.flatnonzero(row != -2)
                s = scores[u, ids]
                p = np.zeros((len(ids), len(NAMES)))
                p[:, 0] = row[ids]
                for j, z in enumerate(projector.codes[ids].T):
                    counts = np.bincount(z)
                    p[:, j + 1] = np.bincount(z, weights=row[ids])[z] / counts[z]
                    if j == 3:
                        p[:, 7] = (p[:, 0] - p[:, 4]) * projector.located[ids]
                        p[:, 8] = (p[:, 0] - p[:, 4]) * (counts[z] >= 8)
                        p[:, 9] = p[:, 0] * (counts[z] == 1)
                    if j == 5:
                        p[:, 10] = (p[:, 0] - p[:, 6]) * (counts[z] >= 8)
                w = 1 / np.log2(np.arange(k) + 2)
                order = np.argsort(-s, kind="stable")[:k]
                exact = p[order]
                averaged = np.stack([p[s == s[i]].mean(0) for i in order])
                expected = np.stack(
                    [w @ v / w[: (row == 1).sum()].sum() for v in [exact, averaged]]
                )
                np.testing.assert_allclose(out[u], expected, rtol=0, atol=2e-13)
    print("Stable and tie-averaged utilities agree with full sorting and direct averaging.")


if __name__ == "__main__":
    check()
