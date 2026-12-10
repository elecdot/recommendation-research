"""Try replacing the realized indirect negative mass inside a direct-neighbor gate."""

import argparse
from itertools import product

import numpy as np
from data import ART
from fit import weights_path
from scipy import sparse
from scoring import Fold, cutoff, library, load_fold, membership, rank_block
from study import RESULTS, read_rows, write_rows
from summarize import contrast


def packed(folder, ridge, a, b, fold, inventory=None):
    x = sparse.load_npz(folder / "fit-full.npz")
    warm = x.getnnz(axis=0) > 0
    x = x[:, warm].tocsr()
    h = fold.h[:, warm].tocsr()
    y = fold.y[:, warm].tocsr()
    blocked = (fold.h + fold.known_dislikes)[:, warm].tocsr()
    freq = x.getnnz(axis=0)
    groups = np.floor(np.log2(freq)).astype(int)
    bank = np.load(weights_path(folder, "full", ridge), mmap_mode="r")
    thresh = cutoff(bank, len(warm))
    blocks = []
    for start in range(0, len(bank), 256):
        part = bank[start : start + 256]
        blocks.append(sparse.csr_matrix(np.where(abs(part) >= thresh, part, 0)))
    weights = sparse.vstack(blocks, format="csr").T.tocsr()
    pos = weights.maximum(0).tocsr()
    pos.eliminate_zeros()
    mag = (-weights).maximum(0).tocsr()
    mag.eliminate_zeros()
    del blocks, weights, bank
    adjacency = (x.T @ x).tocsr()
    adjacency.data.fill(1)
    p_direct = pos.multiply(adjacency).tocsr()
    m_direct = mag.multiply(adjacency).tocsr()
    missing = mag - m_direct
    if inventory is not None:
        missing.eliminate_zeros()
        write_rows(
            inventory,
            [
                {
                    "dataset": folder.name,
                    "ridge": ridge,
                    "catalog": len(warm),
                    "warm": int(warm.sum()),
                    "direct_pairs": adjacency.nnz - len(freq),
                    "positive_direct": p_direct.nnz,
                    "positive_indirect": pos.nnz - p_direct.nnz,
                    "negative_direct": m_direct.nnz,
                    "negative_indirect": missing.nnz,
                    "direct_negative_magnitude": m_direct.data.sum(dtype=np.float64),
                    "indirect_negative_magnitude": missing.data.sum(dtype=np.float64),
                    "threshold": thresh,
                }
            ],
        )
    pool = membership(groups, freq.astype(float))
    totals = np.asarray(pool.sum(axis=1))
    den = np.broadcast_to(totals, (len(totals), len(freq))).copy()
    den[groups, np.arange(len(freq))] -= freq
    total_num = (pool @ mag).toarray()
    off_num = (pool @ missing).toarray()
    mean = np.divide(total_num, den, out=np.zeros_like(total_num), where=den > 0).astype(np.float32)
    off_mean = np.divide(off_num, den, out=np.zeros_like(off_num), where=den > 0).astype(np.float32)
    # The adjacency contains the diagonal for every warm item. Subtraction
    # therefore excludes both the target and all of its direct neighbors.
    off_opportunities = totals - (pool @ adjacency).toarray()
    conditional = np.divide(
        off_num, off_opportunities, out=np.zeros_like(off_num), where=off_opportunities > 0
    ).astype(np.float32)
    forbidden = adjacency.copy()
    for i, (start, end) in enumerate(zip(forbidden.indptr[:-1], forbidden.indptr[1:])):
        forbidden.data[start:end] = conditional[groups[i], forbidden.indices[start:end]]
    counts = (h @ membership(groups, np.ones_like(freq, dtype=np.float32)).T).toarray()
    target_counts = fold.y.getnnz(axis=1)
    cases = []
    for start in range(0, h.shape[0], 64):
        stop = min(start + 64, h.shape[0])
        sl = slice(start, stop)
        hist = h[sl]
        bins = counts[sl]
        reach = (hist @ adjacency).toarray() > 0
        reach[blocked[sl].nonzero()] = False
        po = (hist @ pos).toarray()
        pd = (hist @ p_direct).toarray()
        direct = (hist @ m_direct).toarray()
        off = (hist @ missing).toarray()
        e = bins @ mean
        ei = bins @ off_mean
        opportunity = bins @ conditional - (hist @ forbidden).toarray()
        # Residual rounding from complement arithmetic can be tiny at zero.
        np.maximum(opportunity, 0, out=opportunity)
        base = np.float32(a - b) * e + np.float32(b) * direct
        labels = y[sl].toarray()
        for i in range(stop - start):
            keep = reach[i]
            features = np.stack(
                [
                    (po[i] + base[i])[keep],
                    (pd[i] + base[i])[keep],
                    ei[i, keep],
                    (opportunity[i] - ei[i])[keep],
                    (off[i] - opportunity[i])[keep],
                ]
            )
            cases.append((features, labels[i, keep].astype(np.int8), int(target_counts[start + i])))
    return cases


def evaluate(cases, rules, ks):
    # rule=(use_only_direct_positive_weights, expected, opportunity deviation,
    # realized deviation). Sort batches by candidate count to limit padding.
    fun = library()
    ks = np.asarray(ks, np.int32)
    ideal = np.r_[0, np.cumsum(1 / np.log2(np.arange(int(ks.max())) + 2))]
    result = np.empty((len(cases), len(rules), len(ks)))
    order = np.argsort([len(c[1]) for c in cases], kind="stable")
    for start in range(0, len(order), 32):
        ids = order[start : start + 32]
        n = max(int(ks.max()), len(cases[ids[-1]][1]))
        columns = np.zeros((5, len(ids), n), np.float32)
        labels = np.full((len(ids), n), -2, np.int8)
        correction = np.zeros((len(ids), len(ks)))
        for r, i in enumerate(ids):
            f, y, total = cases[i]
            columns[:, r, : len(y)] = f
            labels[r, : len(y)] = y
            correction[r] = ideal[np.minimum(ks, y.sum())] / ideal[np.minimum(ks, total)]
        for mode, t in sorted({(r[0], r[3]) for r in rules}):
            selected = [j for j, r in enumerate(rules) if (r[0], r[3]) == (mode, t)]
            cof = np.asarray([[rules[j][1], rules[j][2]] for j in selected], np.float32)
            base = columns[mode] + np.float32(t) * columns[4]
            output = rank_block(fun, base, columns[2], columns[3], labels, cof, ks)[:, :, :, 0]
            result[np.ix_(ids, selected, np.arange(len(ks)))] = output * correction[:, None, :]
    return result


def run(name, stage):
    folder = ART / name
    cfg = next(
        r
        for r in read_rows(RESULTS / "choices.csv")
        if r["dataset"] == name and r["density"] == "p01" and r["family"] == "split"
    )
    ridge, a, b = [float(cfg[k]) for k in ("ridge", "a", "b")]
    key = RESULTS / "gated-validation" / f"{name}.csv"
    locked = key.with_name(f"{name}-choices.csv")
    fixed = {
        "native": (0, b, b, b),
        "drop_realized_only": (0, 0, 0, 0),
        "replace_original_mean": (0, b, 0, 0),
        "replace_opportunity": (0, b, b, 0),
    }
    inventory = RESULTS / "gated-weights" / f"{name}.csv"
    if stage == "inventory":
        packed(folder, ridge, a, b, load_fold(folder, "val", 1), inventory)
        return
    if stage == "val":
        fold = load_fold(folder, "val", 1024)
        cases = packed(folder, ridge, a, b, fold, inventory)
        # Keep the second-stage comparison identified even if the first-stage
        # global ranker selected no history-specific residual.
        unit = max(1.0, abs(b))
        oriented = unit if b >= 0 else -unit
        levels = sorted({b, *(unit * v for v in (-4, -2, -1, -0.5, 0, 0.5, 1, 2, 4))})
        residual_levels = list(dict.fromkeys([-oriented, 0, 0.5 * oriented, oriented, 2 * oriented, b]))
        rules = [(0, z, w, t) for z, w, t in product(levels, levels, residual_levels)]
        rules += [(1, z, w, 0) for z, w in product(levels, repeat=2)]
        values = evaluate(cases, rules, [100])[:, :, 0].mean(0)
        scored = dict(zip(rules, values))

        def eligible(rule, family):
            mode, _, w, t = rule
            return {
                "full": mode == 0,
                "without_indirect_negative": mode == 0 and t == 0,
                "without_indirect_weights": mode == 1 and t == 0,
                "separate_mean_only": mode == 0 and w == 0 and t == 0,
            }[family]

        families = [
            "full",
            "without_indirect_negative",
            "without_indirect_weights",
            "separate_mean_only",
        ]
        extra = set()
        for fam in families:
            p = max((r for r in scored if eligible(r, fam)), key=scored.get)
            _, z, w, t = p

            def near(v):
                step = 0.25 * max(abs(v), unit)
                return (v - step, v, v + step)

            extra.update(
                (p[0], *q)
                for q in product(
                    near(z),
                    near(w) if fam != "separate_mean_only" else [0],
                    near(t) if fam == "full" else [0],
                )
            )
        extra = sorted(extra - set(scored))
        scored.update(zip(extra, evaluate(cases, extra, [100])[:, :, 0].mean(0)))
        write_rows(
            key,
            [
                {"direct_positive": m, "z": z, "w": w, "t": t, "ndcg100": f"{v:.9f}"}
                for (m, z, w, t), v in scored.items()
            ],
        )
        nominated = {
            fam: sorted((r for r in scored if eligible(r, fam)), key=scored.get, reverse=True)[:3]
            for fam in families
        }
        allval = load_fold(folder, "val")
        other = np.setdiff1d(allval.sample, fold.sample)
        if len(other):
            ii = np.sort(np.random.default_rng(48791).choice(other, min(2048, len(other)), False))
            rest = Fold(
                *(v[ii] for v in (allval.h, allval.y, allval.dislikes, allval.known_dislikes)), ii
            )
            candidates = sorted({candidate for group in nominated.values() for candidate in group})
            del cases
            more = evaluate(packed(folder, ridge, a, b, rest), candidates, [100])[:, :, 0].mean(0)
            for r, s in zip(candidates, more):
                scored[r] = (len(fold.sample) * scored[r] + len(ii) * s) / (len(fold.sample) + len(ii))
        best = {fam: max(v, key=scored.get) for fam, v in nominated.items()}
        write_rows(
            locked,
            [
                {
                    "model": fam,
                    "direct_positive": r[0],
                    "z": r[1],
                    "w": r[2],
                    "t": r[3],
                    "ndcg100": f"{scored[r]:.9f}",
                }
                for fam, r in best.items()
            ],
        )
    else:
        chosen = {
            r["model"]: (int(r["direct_positive"]), *(float(r[k]) for k in ("z", "w", "t")))
            for r in read_rows(locked)
        }
        choices = dict(**fixed, **chosen)
        ks = [20, 100, 500]
        fold = load_fold(folder, "test")
        values = evaluate(packed(folder, ridge, a, b, fold), list(choices.values()), ks)
        out = {k: v for k, v in zip(choices, values.transpose(1, 0, 2))}
        rows = []
        for lhs in ("native", "full"):
            for rhs, data in out.items():
                for j, k in enumerate(ks):
                    rows.append(dict(left=lhs, right=rhs, k=k, **contrast(out[lhs][:, j], data[:, j])))
        write_rows(RESULTS / "gated-test" / f"{name}.csv", rows)
        if name in ("yelp", "beer"):
            reference = next(
                r
                for r in read_rows(RESULTS / "neighbor-candidates" / f"{name}-p01.csv")
                if r["comparison"] == "keep_minus_drop_indirect_residual" and r["k"] == "100"
            )
            np.testing.assert_allclose(
                out["native"][:, 1].mean(), float(reference["left_mean"]), atol=2e-6
            )
            np.testing.assert_allclose(
                out["replace_original_mean"][:, 1].mean(), float(reference["right_mean"]), atol=2e-6
            )
        np.savez_compressed(folder / "events-gated-audit.npz", **out)
    print("gated audit", stage, name, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test", "inventory"])
    p.add_argument("dataset", choices=["yelp", "beer", "gowalla"])
    args = p.parse_args()
    run(args.dataset, args.stage)
