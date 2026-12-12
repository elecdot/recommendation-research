"""Read-only regeneration of the latent partitions and low-rank controls in a new BLAS process."""

import argparse
import os

import numpy as np
from common import CACHE, OUT, array_hash
from compact import cyclic_svd, learned_groups
from context import TASKS, context
from operating import compile_rule, nominees, record_id
from serving import Runtime
from study import write_rows
from supplement import G, cost_proxy, make


def compare(name):
    ctx = context(name)
    n = int(os.environ["OPENBLAS_NUM_THREADS"])
    data = []
    for key in ("visits-64", "visits-256", "negative-256"):
        original = ctx.encoder.labels(key)
        kind, k = key.split("-")
        raw = learned_groups(ctx.encoder.x, ctx.sc, kind, int(k))
        delta = np.count_nonzero(raw != original)
        data.append(
            {
                "threads": n,
                "component": key,
                "same": array_hash(raw) == array_hash(original),
                "changed": int(delta),
                "total": len(raw),
            }
        )
        print(name, n, key, int(delta), flush=True)
    rule = nominees(name)
    budget = cost_proxy(make(ctx, G, None))
    for key in ("rank:8", "rank:64", "matched:rank"):
        file = CACHE / name / "packed" / (key.replace(":", "-") + ".npz")
        model = Runtime.read(file)
        blob = compile_rule(ctx, rule[key], budget)
        count = sum(np.count_nonzero(blob[k] != v) for k, v in model.arrays.items())
        data.append(
            {
                "threads": n,
                "component": key,
                "same": record_id(blob) == record_id(model.arrays),
                "changed": int(count),
                "total": sum(v.size for v in blob.values()),
            }
        )
        print(name, n, key, int(count), flush=True)
        del model, blob
    _, v = cyclic_svd(ctx.encoder.x, 256, 981651, power=4)
    with np.load(CACHE / name / "whole/svd.npz") as f:
        old = f["v"]
    data.append(
        {
            "threads": n,
            "component": "svd",
            "same": np.array_equal(old, v),
            "changed": int(np.sum(old != v)),
            "total": v.size,
        }
    )
    write_rows(OUT / "posthoc" / f"{name}-spectral-{n}.csv", data)
    print(name, n, "svd", data[-1]["same"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", choices=TASKS, nargs="+")
    for name in p.parse_args().names:
        compare(name)
