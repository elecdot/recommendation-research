"""Full, unpruned exact EASE on the same screen, catalog and six-ridge grid."""

import argparse
import hashlib
from itertools import product

import numpy as np
from common import KS, OUT, array_hash, fold_hash, load, read, save_json
from competitors import GAIN, OFFSET, RIDGES
from context import TASKS, base_data, development
from margins import digest_matrix
from metrics import grid_kernel, rank
from nulls import fitted_blocks
from range_rank import block, plan
from scipy import sparse
from scoring import membership
from study import write_rows


def dense_features(x, h, ridge):
    """Stream a warm target block at a time. Never keep a catalog-square array."""
    freq = x.getnnz(axis=0)
    warm = np.flatnonzero(freq)
    pop = freq[warm]
    octave = np.floor(np.log2(pop)).astype(int)
    group = membership(octave, pop.astype(float))
    total = np.asarray(group.sum(axis=1)).ravel()
    codes = membership(octave, np.ones(len(pop), np.float32))
    sub = h[:, warm].tocsr()
    n, t = len(warm), len(total)
    positive = np.zeros(h.shape, dtype=np.float32)
    negative = np.zeros_like(positive)
    mean = np.zeros((t, h.shape[1]), np.float32)
    count = 0
    fingerprint = hashlib.sha256()
    for start, rows in fitted_blocks(x[:, warm].tocsr(), ridge):
        assert start == count and np.all(np.isfinite(rows))
        fingerprint.update(rows.view(np.uint8))
        count += len(rows)
        idx = np.arange(start, count)
        target = warm[idx]
        assert not np.any(rows[np.arange(len(idx)), idx])
        signed = np.ascontiguousarray(rows.T)
        positive[:, target] = sub @ np.maximum(signed, 0)
        mag = np.maximum(-signed, 0)
        negative[:, target] = sub @ mag
        numer = group @ mag
        denom = np.broadcast_to(total[:, None], numer.shape).copy()
        denom[octave[idx], np.arange(len(idx))] -= pop[idx]
        mean[:, target] = np.divide(numer, denom, out=np.zeros_like(numer), where=denom > 0)
    assert count == n
    sig = {
        "table_sha256": fingerprint.hexdigest(),
        "mean_sha256": array_hash(mean),
        "warm": n,
        "weights_bytes": 4 * n * n,
        "training": digest_matrix(x),
    }
    return (positive, negative, (sub @ codes.T).toarray(), mean), sig


def batches(scores, fold, offset=0):
    p, m, g, mean = scores
    for start in range(0, len(fold.sample), 32):
        end = min(start + 32, len(fold.sample))
        idx = slice(start + offset, end + offset)
        yield p[idx], m[idx], g[idx] @ mean, fold.labels(start, end)


def scan(scores, fold, params, offset=0):
    parts = []
    grid = plan([(a, 0.0, b) for a, b in params])
    for p, m, e, y in batches(scores, fold, offset):
        results = block(grid_kernel(), grid, (p, e, e, m, y), (100,), False)[0]
        parts.append(results[:, :, 0])
    return np.concatenate(parts).mean(0)


def select(scores, screen, valid, ridge):
    first = list(product(OFFSET, GAIN))
    values = dict(zip(first, scan(scores, screen, first)))
    winner = max(first, key=lambda k: (values[k], -abs(k[1]), -abs(k[0])))
    a, b = winner
    u, v = (max(0.25, abs(x) / 4) for x in winner)
    delta = (-1.0, -0.5, 0.0, 0.5, 1.0)
    second = sorted({(a + s * u, b + t * v) for s, t in product(delta, repeat=2)} - set(first))
    if second:
        values.update(zip(second, scan(scores, screen, second)))
    top = sorted(values, key=lambda k: (-values[k], abs(k[1]), abs(k[0])))[:5]
    finalists = list(dict.fromkeys(top + [(0, -1), (0, 0), (0, 1)]))
    n, m = len(screen.sample), len(valid.sample)
    others = dict(zip(finalists, scan(scores, valid, finalists, n)))
    rows = []
    for (a, b), s in values.items():
        val = others.get((a, b))
        pooled = "" if val is None else (s * n + val * m) / (n + m)
        rows.append(
            {
                "ridge": ridge,
                "a": a,
                "b": b,
                "screen": s,
                "validation": "" if val is None else val,
                "pooled": pooled,
            }
        )
    return rows


def train(name):
    x, _ = base_data(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    h = sparse.vstack((screen.h, valid.h), format="csr")
    selected = []
    for r in RIDGES:
        path = OUT / name / "dense" / f"ridge-{r}.csv"
        sigpath = path.with_suffix(".json")
        stamp = {
            "ridge": r,
            "training": digest_matrix(x),
            "folds": [fold_hash(screen), fold_hash(valid)],
        }
        if not sigpath.exists():
            scores, record = dense_features(x, h, r)
            rows = select(scores, screen, valid, r)
            del scores
            write_rows(path, rows)
            save_json(sigpath, {**record, **stamp})
        record = load(sigpath)
        assert all(record[k] == v for k, v in stamp.items())
        pool = [
            {k: float(v) for k, v in row.items()} | {"ridge": r}
            for row in read(path)
            if row["pooled"]
        ]
        assert len(pool) >= 5
        selected.extend(pool)
        print(name, r, max(pool, key=lambda v: v["pooled"]), flush=True)
    rules = {}
    for target, b in (("signed", -1), ("positive", 0), ("absolute", 1), ("tuned", None)):
        pool = [v for v in selected if b is None or (v["a"] == 0 and v["b"] == b)]
        rules["unpruned_" + target] = max(pool, key=lambda v: v["pooled"])
    save_json(OUT / name / "dense/chosen.json", rules)
    print(name, rules, flush=True)


def evaluate(name, fold):
    rules = load(OUT / name / "dense/chosen.json")
    x, _ = base_data(name)
    events = {}
    for ridge in sorted({r["ridge"] for r in rules.values()}):
        scores, stamp = dense_features(x, fold.h, ridge)
        rec = load(OUT / name / "dense" / f"ridge-{ridge}.json")
        assert all(rec[k] == v for k, v in stamp.items())
        for label, r in rules.items():
            if r["ridge"] != ridge:
                continue
            values = []
            for p, m, e, y in batches(scores, fold):
                values.append(rank(p + np.float32(r["a"]) * e + np.float32(r["b"]) * m, y, KS))
            events[label] = np.concatenate(values)
        del scores, p, m, e, y
    return events


def check():
    rng = np.random.default_rng(78231)
    for n, t in ((157, 34), (25, 64)):
        x = (rng.random((n, t)) < 0.17).astype(np.float32)
        x[:, 0] = 0
        x = sparse.csr_matrix(x)
        h = sparse.csr_matrix((rng.random((50, t)) < 0.14).astype(np.float32))
        (p, m, _g, mean), _ = dense_features(x, h, 16)
        gram = (x.T @ x).toarray().astype(float)
        inv = np.linalg.inv(gram + 16 * np.eye(t))
        b = -inv / np.diag(inv)
        np.fill_diagonal(b, 0)
        np.testing.assert_allclose(p, h @ np.maximum(0, b), atol=1e-6)
        np.testing.assert_allclose(m, h @ np.maximum(0, -b), atol=1e-6)
        freq = x.getnnz(axis=0)
        for i, row in enumerate(mean):
            for j in range(t):
                ids = (freq >= 2**i) & (freq < 2 ** (i + 1)) & (np.arange(t) != j)
                v = np.average(np.maximum(-b[ids, j], 0), weights=freq[ids]) if ids.any() else 0
                np.testing.assert_allclose(row[j], v, atol=1e-6)
    print("Both unpruned solvers, the cold column and leave-one-out means match the dense oracle.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", nargs="*", choices=(*TASKS, "check"))
    for name in parser.parse_args().platform:
        check() if name == "check" else train(name)
