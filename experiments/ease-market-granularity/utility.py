"""Post hoc use of fixed group slots and matched controls, with no changes to scoring rules."""

import argparse
import ctypes
import os
import subprocess
from collections import defaultdict
from functools import cache

import numpy as np
from common import CACHE, HERE, OUT, digest, save_arrays
from context import TASKS, context, features
from metrics import paired
from operating import selected
from readout import deployed, read_events
from sealed import open_role, verify
from study import write_rows
from supplement import CORRECTED, G, make

MODELS = (
    "background",
    "full",
    G,
    CORRECTED,
    "group:exact:reuse",
    "graph_walk",
    "walk_centered_best",
    "locked_correction",
)
PAIRS = (
    ("full", "background"),
    ("full", G),
    ("full", "group:exact:reuse"),
    (G, "background"),
    (G, "locked_correction"),
    (G, CORRECTED),
    ("walk_centered_best", "graph_walk"),
    ("walk_centered_best", "full"),
)
BUCKETS = ("cold", "1", "2-3", "4-7", "8-15", "16-31", "32-63", "64-127", "128+")


@cache
def engine():
    src = HERE / "utility.cpp"
    path = CACHE / f"utility-{digest(src)[:16]}.so"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fopenmp",
                "-shared",
                "-fPIC",
                str(src),
                "-o",
                str(tmp),
            ],
            check=True,
        )
        tmp.replace(path)
    fn = ctypes.CDLL(str(path)).cross_slots
    fn.argtypes = [ctypes.c_int] * 6 + [ctypes.c_void_p] * 10
    fn.restype = None
    return fn


def partitions(market, freq):
    log = np.where(freq > 0, np.floor(np.log2(np.maximum(1, freq))) + 1, 0)
    for name, d in (
        ("market", np.zeros_like(freq)),
        ("market_degree", freq),
        ("market_octave", log),
    ):
        _, group, size = np.unique(
            np.column_stack((market, d)), axis=0, return_inverse=True, return_counts=True
        )
        yield (
            name,
            tuple(
                np.ascontiguousarray(arr, np.int32)
                for arr in (group, np.r_[0, np.cumsum(size)], np.argsort(group, kind="stable"))
            ),
        )


def compare(labels, scores, ids, group, requests):
    methods, users, n = scores.shape
    k = ids.shape[-1]
    assert (
        scores.flags.c_contiguous
        and scores.dtype == np.float32
        and ids.dtype == np.uint16
        and ids.flags.c_contiguous
    )
    assert labels.shape == (users, n) and labels.flags.c_contiguous and labels.dtype == np.int8
    assert np.all(ids < n) and ids.shape == (methods, users, k)
    assert np.all(
        np.take_along_axis(np.broadcast_to(labels, scores.shape), ids.astype(np.int32), axis=2)
        != -2
    )
    assert np.all(np.diff(np.sort(ids.astype(int), axis=2), axis=2) > 0)
    targets = np.ascontiguousarray(requests, np.int32)
    assert (
        targets.shape == (len(requests), 2) and np.max(targets) < methods and np.min(targets) >= 0
    )
    results = np.zeros((users, len(requests)))
    wins = np.zeros((users, methods, 2))
    count = np.zeros((users, 2), np.int32)
    arrays = (targets, *group, labels, scores, ids, results, wins, count)
    engine()(
        methods, users, n, k, len(group[1]) - 1, len(targets), *(x.ctypes.data for x in arrays)
    )
    return results, wins, count


def choices():
    queries = [(i, i) for i in range(len(MODELS))]
    for a, b in PAIRS:
        queries.extend([(MODELS.index(a), MODELS.index(b)), (MODELS.index(b), MODELS.index(a))])
    return queries


def collect(ctx, fold):
    models = [deployed(ctx.name, key) for key in MODELS[:-1]]
    corrected = make(ctx, CORRECTED, None)
    b = selected(ctx.name, G)
    requests = choices()
    bins = dict(partitions(ctx.market, ctx.sc.freq))
    arrays = defaultdict(list)
    start = 0
    for h, labels, p, e, d, m, base in features(ctx, fold):
        scores = []
        rankings = []
        for op in models:
            ids, _, _, row = op.predict(h, 100, True)
            scores.append(row)
            rankings.append(ids)
        q = base + np.float32(b) * (corrected.score(h) - d)
        q[labels == -2] = -np.inf
        top = np.argsort(-q, axis=1, kind="stable")[:, :100].astype(np.uint16)
        ranks = np.ascontiguousarray(np.stack([*rankings, top]))
        raw = np.ascontiguousarray(np.stack([*scores, q]))
        arrays["ranks"].append(ranks.swapaxes(0, 1))
        for name, parts in bins.items():
            values = compare(labels, raw, ranks, parts, requests)
            for key, x in zip(("outcome", "wins", "count"), values):
                arrays[name + "_" + key].append(x)
        start += len(labels)
        if start % 2048 == 0:
            print(ctx.name, start, flush=True)
    return {k: np.concatenate(v) for k, v in arrays.items()}


def summary(ctx, fold, arrays, official, out):
    pos = fold.y.nnz
    details, change, aucs = [], [], []
    for group in ("market", "market_degree", "market_octave"):
        cross = arrays[group + "_outcome"]
        for j, key in enumerate(MODELS):
            np.testing.assert_allclose(cross[:, j], official[key][:, 1], rtol=0, atol=2e-13)
        for i, (a, b) in enumerate(PAIRS):
            aa = cross[:, MODELS.index(a)]
            bb = cross[:, MODELS.index(b)]
            ab = cross[:, len(MODELS) + 2 * i]
            ba = cross[:, len(MODELS) + 2 * i + 1]
            within = ((ba - bb) + (aa - ab)) * 0.5
            slots = ((ab - bb) + (aa - ba)) * 0.5
            np.testing.assert_allclose(slots + within, aa - bb, rtol=0, atol=1.0e-14)
            for k, delta in (
                ("total", aa - bb),
                ("group_positions", slots),
                ("members", within),
                ("A_members_on_B", ba - bb),
                ("A_positions_on_B", ab - bb),
            ):
                details.append(dict(group=group, lhs=a, rhs=b, term=k, **paired(delta)))
        for i, threshold in enumerate((1, 8)):
            count = arrays[group + "_count"][:, i]
            keep = count > 0
            prob = arrays[group + "_wins"][keep, :, i] / count[keep, None]
            assert 0 <= prob.min() and prob.max() <= 1
            for a, b in PAIRS:
                aucs.append(
                    dict(
                        group=group,
                        controls=threshold,
                        lhs=a,
                        rhs=b,
                        matched=int(count.sum()),
                        all_targets=pos,
                        target_share=count.sum() / pos,
                        **paired(prob[:, MODELS.index(a)], prob[:, MODELS.index(b)]),
                    )
                )
    write_rows(out / "crossed-order.csv", details)
    write_rows(out / "within-auc.csv", aucs)
    pop = ctx.sc.freq
    tag = np.searchsorted(np.array([1, 2, 4, 8, 16, 32, 64, 128]), pop, side="right")
    n = len(fold.sample)
    targets = fold.y.getnnz(axis=0)
    users = np.repeat(np.arange(n), 100)
    ideal = (1 / np.log2(np.arange(100) + 2.0)).cumsum()[np.minimum(100, fold.y.getnnz(axis=1)) - 1]
    target_count = fold.y.getnnz(axis=1)
    weight = 1 / np.log2(np.arange(100) + 2.0)
    summary_rows, by_band = [], []
    utility = {}
    for j, name in enumerate(MODELS):
        rank = arrays["ranks"][:, j, :]
        hits = np.asarray(fold.y[users, rank.ravel()]).reshape(n, 100)
        gain = hits * weight / ideal[:, None]
        np.testing.assert_allclose(gain.sum(1), official[name][:, 1], rtol=0, atol=2.0e-13)
        totals = np.bincount(rank.ravel(), minlength=len(pop))
        positive = np.bincount(rank[hits > 0].ravel(), minlength=len(pop))
        assert np.all(positive <= targets)
        item_recall = np.divide(
            positive, targets, out=np.zeros_like(positive, dtype=float), where=targets > 0
        )
        summary_rows.append(
            {
                "model": name,
                "ndcg": gain.sum() / n,
                "user_recall": (hits.sum(1) / target_count).mean(),
                "interaction_recall": positive.sum() / pos,
                "item_recall": item_recall[targets > 0].mean(),
                "items_with_targets": int(np.sum(targets > 0)),
                "coverage": np.mean(totals > 0),
                "effective_items": 1 / np.sum((totals / totals.sum()) ** 2),
                "mean_degree": pop[rank].mean(),
                "mean_log2_degree": np.log2(1 + pop[rank]).mean(),
            }
        )
        per = []
        for b, label in enumerate(BUCKETS):
            mask = tag == b
            total = int(np.sum(targets[mask]))
            observed = int(np.sum(positive[mask]))
            part = (gain * (tag[rank] == b)).sum(1)
            per.append(part)
            by_band.append(
                {
                    "model": name,
                    "degree_band": label,
                    "items": int(mask.sum()),
                    "targets": total,
                    "hits": observed,
                    "interaction_recall": observed / total if total else "",
                    "slot_share": totals[mask].sum() / (100 * n),
                    "ndcg": part.mean(),
                }
            )
        utility[name] = np.stack(per, 1)
        np.testing.assert_allclose(utility[name].sum(1), gain.sum(1), atol=2e-14)
    for a, b in PAIRS:
        for j, label in enumerate(BUCKETS):
            change.append(
                dict(lhs=a, rhs=b, degree_band=label, **paired(utility[a][:, j], utility[b][:, j]))
            )
    write_rows(out / "popularity.csv", summary_rows)
    write_rows(out / "bands.csv", by_band)
    write_rows(out / "band-changes.csv", change)


def main(name, role):
    assert role != "suffix"
    verify(name)
    fold = open_role(name, role, True)
    ctx = context(name)
    ref = read_events(name, role, ["native", "packed"])["ndcg"]
    output = OUT / "assessment" / f"{name}-{role}"
    output.mkdir(parents=True, exist_ok=True)
    data = collect(ctx, fold)
    summary(ctx, fold, data, ref, output)
    save_arrays(CACHE / name / "events" / role / "utility.npz", **data)
    print("All eligibility and original NDCG checks pass", name, role, flush=True)


def check():
    rng = np.random.default_rng(89257)
    n, m, u, k = 171, 4, 31, 16
    y = rng.choice(np.array([-2, 0, 1], np.int8), size=(u, n), p=[0.11, 0.7, 0.19])
    z = rng.integers(-2, 3, (m, u, n)).astype(np.float32)
    z[:, y == -2] = -np.inf
    order = np.argsort(-z, axis=2, kind="stable")
    top = order[:, :, :k].astype(np.uint16)
    queries = [(a, b) for a in range(m) for b in range(m)]
    for name, group in partitions(rng.integers(-1, 3, n), rng.integers(0, 12, n)):
        out, wins, counts = compare(y, z, top, group, queries)
        codes = group[0]
        for j in range(u):
            v = np.zeros((m, 2))
            support = np.zeros(2)
            for id_ in np.flatnonzero(y[j] == 1):
                others = (codes == codes[id_]) & (y[j] == 0)
                for i, thresh in enumerate((1, 8)):
                    if others.sum() < thresh:
                        continue
                    support[i] += 1
                    for r in range(m):
                        dif = z[r, j, id_] - z[r, j, others]
                        v[r, i] += np.mean((dif > 0) + 0.5 * (dif == 0))
            np.testing.assert_allclose(v, wins[j], atol=1.0e-13)
            np.testing.assert_array_equal(support, counts[j])
            for i, (a, b) in enumerate(queries):
                occupied = set()
                weighted = 0.0
                for r, g in enumerate(codes[top[a, j]]):
                    p = next(h for h in order[b, j] if codes[h] == g and h not in occupied)
                    occupied.add(p)
                    weighted += y[j, p] / np.log2(2.0 + r)
                ideal = np.sum(1 / np.log2(np.arange(min(k, np.sum(y[j] == 1))) + 2.0))
                assert abs(weighted / ideal - out[j, i]) < 1.0e-12
    print("All crossed group rankings and matched pairs agree with enumeration.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=(*TASKS, "check"))
    parser.add_argument("--role", default="test")
    args = parser.parse_args()
    if args.platform == "check":
        check()
    else:
        main(args.platform, args.role)
