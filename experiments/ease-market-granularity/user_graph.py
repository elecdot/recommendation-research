"""A compact user-pivot competitor and a pure SVD projection baseline."""

import argparse

import numpy as np
from common import CACHE, OUT, save_arrays, save_json
from compact import cyclic_svd
from context import TASKS, base_data, development
from metrics import rank
from study import write_rows

CAPS = (8, 16, 32, 64, 128, 256, 512, 1024, 0)


def user_scores(x, h, method, cap):
    """Resource weighting on both sides. Cosine can select a different user subset."""
    freq = np.maximum(x.getnnz(axis=0), 1).astype(np.float32)
    length = np.maximum(x.getnnz(axis=1), 1).astype(np.float32)
    common = (h @ x.T).tocsr()
    common.sort_indices()
    resource = (h.multiply(1 / freq) @ x.T).tocsr()
    resource.sort_indices()
    assert np.array_equal(common.indices, resource.indices) and np.array_equal(
        common.indptr, resource.indptr
    )
    cos = common.data / np.sqrt(length[common.indices])
    weight = cos if method == "cosine" else resource.data
    key = cos if method != "resource" else resource.data
    rows = resource.copy()
    if method == "cosine":
        rows.data = weight.copy()
    else:
        rows.data /= length[rows.indices]
    if cap:
        for i, j in zip(rows.indptr[:-1], rows.indptr[1:]):
            if j - i > cap:
                order = np.argsort(-key[i:j], kind="stable")
                rows.data[i + order[cap:]] = 0
        rows.eliminate_zeros()
    return (rows @ x).toarray(order="C")


def evaluate(x, fold, rules, vectors=None, ks=(100,)):
    results = []
    for start in range(0, len(fold.sample), 64):
        end = min(start + 64, len(fold.sample))
        h = fold.h[start:end]
        labels = fold.labels(start, end)
        block = []
        for method, cap in rules:
            if method == "svd":
                v = vectors[:cap]
                score = (h @ v.T) @ v
            else:
                score = user_scores(x, h, method, cap)
            block.append(rank(score, labels, ks))
        results.append(np.stack(block, axis=1))
    return np.concatenate(results)


def screen(name):
    x, _ = base_data(name)
    first = development(name, "screen")
    other = development(name, "validation")
    rules = [(method, k) for method in ("resource", "cosine_select", "cosine") for k in CAPS]
    rules += [("svd", r) for r in (16, 32, 64, 128, 256)]
    offline = CACHE / name / "whole" / "svd.npz"
    if not offline.exists():
        _, v = cyclic_svd(x, 256, 981651, power=4)
        save_arrays(offline, v=v)
    else:
        with np.load(offline) as f:
            v = f["v"]
    a = evaluate(x, first, rules, v).mean(0)[:, 0]
    b = evaluate(x, other, rules, v).mean(0)[:, 0]
    pooled = (a * len(first.sample) + b * len(other.sample)) / (
        len(first.sample) + len(other.sample)
    )
    rows = [
        {"method": method, "cap": k, "screen": a[i], "validation": b[i], "pooled": pooled[i]}
        for i, (method, k) in enumerate(rules)
    ]
    chosen = {
        m: max((r for r in rows if r["method"] == m), key=lambda r: r["pooled"])
        for m in ("resource", "cosine_select", "cosine", "svd")
    }
    write_rows(OUT / name / "user-graph-grid.csv", rows)
    save_json(OUT / name / "user-graphs.json", chosen)
    print(name, chosen, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    args = parser.parse_args()
    screen(args.platform)
