"""Price Z and three individually calibrated additions, with end-to-end ranking checks."""

import argparse
import ctypes
import os
import subprocess
from functools import cache

import numpy as np
from spatial_additions import ROLES, blocks, cohort, inputs

# isort: split
from common import CACHE, KS, OUT, digest, load, read, save_arrays
from metrics import paired
from operating import score_positions
from population import HERE, RESULT, WORK
from runtime import Geo, Prior
from serving import ptr
from study import write_rows

ARMS = ("Z", "M", "binary", "W4")
REACH = ("direct", "other_warm", "cold")


class Extra(ctypes.Structure):
    _fields_ = [("mode", ctypes.c_int), ("slope", ctypes.c_float)] + [
        (k, ctypes.c_void_p) for k in ("start", "column", "value", "mean")
    ]


@cache
def kernel():
    src = HERE / "spatial_cost.cpp"
    version = digest(src)[:16] + digest(HERE / "area.cpp")[:16]
    path = WORK / f"extra-{version}.so"
    if not path.is_file():
        tmp = path.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(path)
    func = ctypes.CDLL(str(path)).extra_score
    cptr = ctypes.c_void_p
    func.argtypes = [
        ctypes.POINTER(Prior),
        ctypes.POINTER(Extra),
        ctypes.c_int,
        cptr,
        cptr,
        ctypes.c_int,
        cptr,
        cptr,
        cptr,
    ]
    func.restype = ctypes.c_uint64
    return func


class Combined(Geo):
    def __init__(self, b, key, coefficient):
        self.model = b.op.model
        self.arrays = dict(b.op.arrays)
        self.extra = Extra()
        self.extra.mode = ARMS.index(key)
        self.extra.slope = coefficient
        assert self.model.kind == 3 and self.model.wptr and self.model.n < 65535
        if key != "Z":
            x = b.static.fixed if key == "W4" else b.ctx.sc.negative
            assert x.shape == (self.model.n, self.model.n)
            assert x.indptr.dtype == np.int32 and x.data.dtype == np.float32
            assert (
                len(x.indices) == x.indptr[-1]
                and x.indices.min() >= 0
                and x.indices.max() < self.model.n
            )
            data = {
                "start": x.indptr,
                "column": x.indices.astype(np.uint16),
                "mode": np.array([self.extra.mode], np.int32),
                "slope": np.array([coefficient], np.float32),
            }
            if key != "binary":
                data["value"] = x.data
            if key == "W4":
                assert b.static.expected.dtype == np.float32
                data["mean"] = b.static.expected
            self.arrays.update(data)
            for k in ("start", "column", "value", "mean"):
                setattr(self.extra, k, ptr(data.get(k)))
        self.call = kernel()

    def fn(self, op, *args):
        return self.call(op, ctypes.byref(self.extra), *args)


def models(b):
    log = load(OUT / "posthoc" / f"{b.name}-additions.json")
    assert log["source"] == b.spec and log["grid"] == digest(
        OUT / "posthoc" / f"{b.name}-additions.csv"
    )
    return {k: Combined(b, k, 0.0 if k == "Z" else log["choices"][k]["slope"]) for k in ARMS}


def validate(b, bank):
    f = cohort(b.name, "validation")
    offset = 0
    report = {
        k: {"error": 0.0, "different_values": 0, "different_items": 0, "different_order": 0}
        for k in ARMS
    }
    for z, values, y in blocks(b, f):
        h = f.h[offset : offset + len(z)]
        offset += len(z)
        for label, m in bank.items():
            expected = z if label == "Z" else z + np.float32(m.extra.slope) * values[label]
            idx, _, _, scores = m.predict(h, 100, True)
            eligible = y != -2
            np.testing.assert_array_equal(np.isneginf(scores), ~eligible)
            actual = scores[eligible]
            original = expected[eligible]
            if label != "W4":
                np.testing.assert_array_equal(actual, original)
            else:
                np.testing.assert_allclose(actual, original, atol=2e-6, rtol=2e-5)
            entry = report[label]
            entry["error"] = max(entry["error"], float(np.max(np.abs(actual - original))))
            entry["different_values"] += int(np.count_nonzero(actual != original))
            np.testing.assert_array_equal(idx, np.argsort(-scores, axis=1, kind="stable")[:, :100])
            target = np.argsort(-np.where(eligible, expected, -np.inf), axis=1, kind="stable")[
                :, :100
            ]
            entry["different_order"] += int(np.sum(np.any(target != idx, axis=1)))
            entry["different_items"] += int(np.sum(np.any(np.sort(target) != np.sort(idx), axis=1)))
    assert offset == len(f.sample)
    rows = [dict(arm=k, users=offset, payload=bank[k].payload(), **v) for k, v in report.items()]
    write_rows(OUT / "posthoc" / f"{b.name}-spatial-checks.csv", rows)
    print(b.name, rows, flush=True)


def components(b, f, ids):
    users = np.repeat(np.arange(len(ids), dtype=np.int32), ids.shape[1])
    discounts = 1.0 / np.log2(2.0 + np.arange(100))
    hit = np.asarray(f.y[users, ids.ravel().astype(np.int32)]).reshape(ids.shape)
    weights = hit * discounts
    ideal = discounts.cumsum()[np.minimum(f.y.getnnz(axis=1), 100) - 1]
    flags = []
    for l in range(0, len(ids), 64):
        keep = ids[l : l + 64]
        score = f.h[l : l + 64] @ b.static.operator
        row = np.repeat(np.arange(len(keep)), keep.shape[1])
        direct = np.asarray(score[row, keep.ravel().astype(np.int32)]).reshape(keep.shape) > 0
        warm = b.ctx.sc.freq[keep] > 0
        assert not np.any(direct & ~warm)
        flags.append(np.stack([direct, warm & ~direct, ~warm], axis=1))
    masks = np.concatenate(flags)
    np.testing.assert_array_equal(masks.sum(axis=1), np.ones_like(weights))
    parts = (weights[:, None, :] * masks).sum(axis=2) / ideal[:, None]
    return parts, masks.sum(axis=2)


def assess(b, bank, role):
    assert role in ROLES[b.name]
    f = cohort(b.name, role)
    dest = RESULT if b.name == "transfer" else OUT / "assessment" / f"{b.name}-{role}"
    path = WORK if b.name == "transfer" else CACHE / b.name / "events" / role
    archive = path / "spatial-additions.npz"
    rows, changes, events, slots, comp = [], [], {}, {}, {}
    for name, m in bank.items():
        ids = m.predict(f.h)[0]
        z, recall = score_positions(ids, f, (100,))
        events[name] = z[:, 0]
        with np.load(archive) as v:
            ref = v[name]
        if name != "W4":
            np.testing.assert_allclose(ref, events[name], rtol=0.0, atol=2e-13)
        parts, count = components(b, f, ids)
        np.testing.assert_allclose(parts.sum(axis=1), events[name], rtol=0.0, atol=2e-13)
        slots[name] = count
        comp[name] = parts
        gap = events[name] - ref
        rows.append(
            {
                "arm": name,
                "users": len(ref),
                "ndcg": events[name].mean(),
                "recall": recall.mean(),
                "different_utility": int((abs(gap) > 2e-13).sum()),
                "max_abs": float(abs(gap).max()),
                "mean_change": gap.mean(),
                "vs_Z": (events[name] - events["Z"]).mean(),
            }
        )
        print(
            b.name,
            role,
            name,
            rows[-1]["ndcg"],
            "changed",
            rows[-1]["different_utility"],
            flush=True,
        )
    for k in ARMS[1:]:
        for j, term in enumerate(REACH):
            changes.append(
                dict(
                    addition=k,
                    reach=term,
                    slots=slots[k][:, j].mean(),
                    base_slots=slots["Z"][:, j].mean(),
                    **paired(comp[k][:, j], comp["Z"][:, j], 36),
                )
            )
    write_rows(dest / "spatial-serving.csv", rows)
    write_rows(dest / "spatial-reach-36.csv", changes)
    save_arrays(path / "spatial-reach.npz", **comp)


def depth(b, bank, role):
    """Measure cutoff sensitivity without changing any choice, including the fitted slope."""
    f = cohort(b.name, role)
    dest = RESULT if b.name == "transfer" else OUT / "assessment" / f"{b.name}-{role}"
    rows = []
    previous = {r["arm"]: r for r in read(dest / "spatial-serving.csv")}
    for label, model in bank.items():
        ids = model.predict(f.h, max(KS))[0]
        ndcg, recall = score_positions(ids, f, KS)
        for j, k in enumerate(KS):
            row = {"arm": label, "k": k, "ndcg": ndcg[:, j].mean(), "recall": recall[:, j].mean()}
            if k == 100:
                for metric in ("ndcg", "recall"):
                    np.testing.assert_allclose(
                        row[metric], float(previous[label][metric]), rtol=0, atol=2e-13
                    )
            rows.append(row)
        print(b.name, role, label, ndcg.mean(axis=0), flush=True)
    write_rows(dest / "spatial-depth.csv", rows)


def timing(b, bank):
    assert os.getenv("OMP_NUM_THREADS") == os.getenv("OPENBLAS_NUM_THREADS") == "1"
    os.sched_setaffinity(0, {load(OUT / "timing/machine.json")["affinity"]})
    rng = np.random.default_rng(929875)
    h = cohort(b.name, "validation").h
    x = h[rng.permutation(h.shape[0])[:512]]
    times = {k: [] for k in ARMS}
    scratch = {k: m.predict(x)[2] for k, m in bank.items()}
    for _ in range(9):
        order = rng.permutation(512)
        rows = x[order]
        for k in rng.permutation(ARMS):
            m = bank[k]
            m.predict(rows[:16])
            times[k].append(m.predict(rows)[1][np.argsort(order)])
    summary = []
    for k, r in times.items():
        s = np.stack(r)
        delta = s - np.stack(times["Z"])
        summary.append(
            {
                "arm": k,
                "payload": bank[k].payload(),
                "scratch": int(scratch[k]),
                "users": x.shape[0],
                "rounds": len(s),
                "mean_us": s.mean(),
                "median_us": np.median(s),
                "p95_us": np.quantile(s, 0.95),
                "median_paired_change_us": np.median(delta),
                "min_mean": delta.mean(1).min(),
                "max_mean": delta.mean(1).max(),
            }
        )
    write_rows(OUT / "posthoc" / f"{b.name}-spatial-serving-cpu.csv", summary)
    save_arrays(
        CACHE / b.name / "spatial-measured.npz", **{k: np.stack(v) for k, v in times.items()}
    )
    print(b.name, [(r["arm"], r["payload"], round(r["median_us"])) for r in summary], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", choices=("time", "validate", "score", "depth"))
    parser.add_argument("names", nargs="+", choices=list(ROLES))
    args = parser.parse_args()
    for name in args.names:
        b = inputs(name)
        candidates = models(b)
        if args.job == "time":
            timing(b, candidates)
        elif args.job == "validate":
            validate(b, candidates)
        else:
            for role in ROLES[name]:
                (depth if args.job == "depth" else assess)(b, candidates, role)
        del b, candidates
