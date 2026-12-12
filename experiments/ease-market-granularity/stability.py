"""Check the objects used as negative-score controls in the market study."""

import argparse
from itertools import combinations
from statistics import median

import numpy as np
from common import OUT, save_json, yelp_bank, yelp_cohorts, yelp_train
from margins import digest_matrix, realize
from markets import by_market, randomize, seed_for
from references import (
    MARGIN_CHAINS,
    OBSERVED_CHAINS,
    YELP_REF,
    classes,
    pair_counts,
    pool,
    read_table,
)
from scipy import sparse
from study import write_rows


def profile_distance(x, market, h, positive):
    warm, groups, labels, sizes = classes(x.getnnz(axis=0), market)
    pairs = pair_counts(sizes)
    item_code = np.full(x.shape[1], len(groups))
    item_code[warm] = labels
    membership = sparse.csr_matrix(
        (np.ones(x.shape[1]), (np.arange(x.shape[1]), item_code)),
        shape=(x.shape[1], len(groups) + 1),
    )
    counts = h @ membership
    eligible = np.asarray(membership.sum(0)) - counts.toarray()
    assert np.all(eligible >= 0)
    p = (h @ positive).toarray()
    p[h.nonzero()] = -np.inf
    near = np.argsort(-p, kind="stable")[:, :100]
    pos100 = np.stack([np.bincount(item_code[row], minlength=len(groups) + 1) for row in near])

    def center(table):
        s = np.column_stack([counts[:, :-1] @ table, np.zeros(len(eligible))])
        return s - np.average(s, weights=eligible, axis=1)[:, None]

    def norm(weight, delta, mean):
        return float(np.sqrt(np.sum(weight * delta**2) / np.sum(weight * mean**2)))

    def distance(a, b):
        delta, mid = a.astype(float) - b, (a.astype(float) + b) * 0.5
        score, base = center(delta), center(mid)
        return {
            "table": norm(pairs, delta, mid),
            "rare": norm(pairs * (pairs <= 1000), delta, mid),
            "common": norm(pairs * (pairs > 1000), delta, mid),
            "score": norm(eligible, score, base),
            "positive100": norm(pos100, score, base),
        }

    return distance


def check_refs(x, market, h, positive, folder, out, length):
    groups = classes(x.getnnz(axis=0), market)[1]
    distance = profile_distance(x, market, h, positive)
    all_chains = MARGIN_CHAINS + OBSERVED_CHAINS
    tables = {i: read_table(folder / f"{i}-{length}.npz", groups) for i in all_chains}
    current = pool(folder, all_chains, length, groups)
    before = pool(folder, all_chains, length // 2, groups)
    late = distance(current, before)
    starts = distance(
        pool(folder, MARGIN_CHAINS, length, groups), pool(folder, OBSERVED_CHAINS, length, groups)
    )
    halves = distance(
        pool(folder, MARGIN_CHAINS[:4], length, groups),
        pool(folder, MARGIN_CHAINS[4:], length, groups),
    )
    within = []
    for i, j in combinations(all_chains, 2):
        if (i in MARGIN_CHAINS) == (j in MARGIN_CHAINS):
            within.append({"i": i, "j": j, **distance(tables[i], tables[j])})
    write_rows(out / f"replicates-{length}.csv", within)
    rows = []
    for key in late:
        noise = median(d[key] for d in within)
        rows.append(
            {
                "statistic": key,
                "pooled_late": late[key],
                "start_gap": starts[key],
                "two_reference_pools": halves[key],
                "same_start_noise": noise,
                "within_tolerance": max(late[key], starts[key]) <= 1.5 * noise,
            }
        )
    write_rows(out / f"training-{length}.csv", rows)
    return all(r["within_tolerance"] for r in rows if r["statistic"] in ("table", "score"))


def check_profiles(fold, market, role, study, length, out):
    x = (fold.h + fold.y).tocsr()
    origins = [greedy_origin(x, market, seed_for(study, i)) for i in range(3)] + [x] * 3
    top = np.argsort(-x.getnnz(axis=0), kind="stable")[:100]
    pairs = np.triu_indices(len(top), 1)
    rows = []
    for t in (length // 2, length):
        draws = []
        for i in range(6):
            start = "margins" if i < 3 else "observed"
            simulated, _ = randomize(x, market, seed_for(study, i), t, start=start, history=fold.h)
            g = (simulated.h + simulated.y).tocsr()
            draws.append(g)
        for i, graph in enumerate(draws):
            original = origins[i]
            stored = original.multiply(graph).nnz / x.nnz
            other = np.mean(
                [original.multiply(g).nnz / x.nnz for j, g in enumerate(draws) if j != i]
            )
            pop = graph[:, top]
            common = (pop.T @ pop).toarray()[pairs]
            rows.append(
                {
                    "role": role,
                    "length": t,
                    "chain": i,
                    "start": "margins" if i < 3 else "observed",
                    "overlap": stored,
                    "independent": other,
                    "excess": stored - other,
                    "popular_rms": float(np.sqrt(np.mean(common**2))),
                    "hash": digest_matrix(graph),
                }
            )
    write_rows(out / f"{role}-{length}.csv", rows)
    end = rows[-6:]
    a, b = (
        np.mean([r["popular_rms"] for r in end if r["start"] == k]) for k in ("observed", "margins")
    )
    return bool(max(abs(r["excess"]) for r in end) <= 0.003 and abs(a - b) <= 0.15 * (a + b) / 2)


def greedy_origin(x, market, seed):
    profiles = by_market(x, market).tocsc()
    freq = x.getnnz(axis=0)
    rows, items = [], []
    for label in np.unique(market[freq > 0]):
        group = int(label) + 1
        sl = slice(profiles.indptr[group], profiles.indptr[group + 1])
        sizes = profiles.data[sl]
        cols = np.flatnonzero((freq > 0) & (market == label))
        block = realize(sizes, freq[cols], seed_for(seed, group, 0))
        rows.append(np.repeat(profiles.indices[sl], sizes))
        items.append(cols[block.indices])
    return sparse.csr_matrix(
        (np.ones(x.nnz, np.float32), (np.concatenate(rows), np.concatenate(items))), shape=x.shape
    )


def main(args):
    out = OUT / "stability"
    x, market = yelp_train()
    screen, check = yelp_cohorts()
    if args.profiles:
        for length in (128, 256, 512):
            passed = [
                check_profiles(f, market, k, s, length, out)
                for f, k, s in ((screen, "screen", 31), (check, "assessment", 32))
            ]
            print("Profile lengths", length, passed, flush=True)
            if all(passed):
                break
        save_json(out / "evaluation.json", {"length": length, "passed": all(passed)})
    else:
        sample = np.sort(np.random.default_rng(61105).choice(len(screen.sample), 128, False))
        ok = check_refs(
            x, market, screen.h[sample], yelp_bank().maximum(0), YELP_REF, out, args.length
        )
        save_json(out / "training.json", {"length": args.length, "passed": ok})
        print("Training length", args.length, ok)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles", action="store_true")
    parser.add_argument("--length", type=int, choices=(128, 256, 512), default=128)
    main(parser.parse_args())
