"""Cheap one-axis tests on the historical Yelp screen before choosing operating points."""

import argparse
import time

import numpy as np
from common import OUT
from context import context, development, features
from metrics import sweep
from study import write_rows
from yelp_probe import SLOPES


def designs():
    yield from (
        "full",
        "support:mean",
        "support:target",
        "group:impute",
        "group:impute:reuse",
        "group:exact:reuse",
        "within:both",
        "within:impute",
    )
    for k in (64, 256, 1024):
        for source in ("visits", "negative"):
            key = f"{source}-{k}"
            yield from (f"group:{key}", f"group:{key}:reuse", f"group:{key}-plain:reuse")
            if k == 256:
                yield f"within:{key}"
    for r in (8, 16, 32, 64):
        yield f"rank:{r}"
    for fraction in (0.0625, 0.125, 0.25):
        for kind in ("abs", "weighted", "rows", "wanda"):
            yield f"prune:{kind}:{fraction}"
        for key in ("backoff", "impute", "visits-256", "negative-256"):
            yield f"exceptions:{key}:{fraction}:leave"
    for mode in ("abs", "residual", "leave:initial"):
        yield f"exceptions:impute:0.25:{mode}"


def storage(sc, branch):
    """Float32 values, uint16 columns and codes, int32 offsets. Shared positive table excluded."""
    payload = 0
    if branch.explicit is not None:
        mat = branch.explicit
        shared = int(mat.sign().multiply(sc.positive.sign()).nnz)
        payload += (mat.nnz - shared) * 6
    if branch.groups is not None:
        mat = branch.groups.table
        payload += len(branch.groups.codes) * 2 + mat.nnz * 6 + mat.indptr.nbytes
    if branch.factors is not None:
        payload += sum(m.nbytes for m in branch.factors)
    return payload


def probe(first, last):
    ctx = context("yelp")
    fold = development("yelp", "screen")
    specs = list(designs())
    path = OUT / f"development/branch-{first}-{last}.csv"
    results = []
    for i, spec in enumerate(specs[first:last], first):
        start = time.monotonic()
        branch = ctx.encoder.build(spec)
        elapsed = time.monotonic() - start
        size = storage(ctx.sc, branch)
        scores = []
        covariance = power = energy = 0.0
        for h, y, p, e, d, m, off in features(ctx, fold):
            estimated = branch.score(h) - d
            scores.append(sweep(off, estimated, SLOPES, y)[:, :, 0])
            diff = m - d
            eligible = y != -2
            covariance += np.sum((diff * estimated)[eligible], dtype=float)
            power += np.sum((estimated**2)[eligible], dtype=float)
            energy += np.sum((diff**2)[eligible], dtype=float)
        values = np.concatenate(scores).mean(0)
        idx = max(range(len(SLOPES)), key=lambda j: (values[j], -abs(SLOPES[j])))
        results.append(
            {
                "number": i,
                "feature": spec,
                "incremental_bytes": size,
                "fraction": size / (6 * ctx.sc.negative.nnz),
                "setup_seconds": elapsed,
                "cosine": covariance / np.sqrt(energy * power),
                "best_beta": SLOPES[idx],
                "ndcg100": values[idx],
                "gain": values[idx] - values[SLOPES.index(0)],
                "fixed": values[SLOPES.index(1.75)] - values[SLOPES.index(0)],
            }
        )
        print(
            i,
            spec,
            f"{size / 1e6:.2f} MB",
            SLOPES[idx],
            round(float(results[-1]["gain"]), 6),
            flush=True,
        )
        write_rows(path, results)
        del branch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--range", nargs=2, type=int, default=(0, len(list(designs()))))
    args = parser.parse_args()
    probe(*args.range)
