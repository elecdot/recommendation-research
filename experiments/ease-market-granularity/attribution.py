"""Two different decompositions of the change of a full-catalog ranking."""

from math import comb

import numpy as np
from arms import group_branch, groups_for
from common import KS, OUT, save_arrays, yelp_cohorts
from metrics import paired, rank
from range_rank import components
from study import write_rows
from tables import GroupTable
from worlds import WORK
from yelp_probe import yelp_basis

RANK_BITS = ("mapped_mix", "market_sequence", "within_market", "unknown_order")
EDGE_BITS = (
    "known_same",
    "known_different",
    "unknown_to_known",
    "known_to_unknown",
    "unknown_to_unknown",
)


def marginal(events, names):
    """Average over all orders of substitution, with the first axis indexed by bit masks."""
    n = len(names)
    assert len(events) == 1 << n
    pieces = {}
    for index, name in enumerate(names):
        bit = 1 << index
        total = np.zeros_like(events[0])
        for mask in range(1 << n):
            if mask & bit:
                continue
            total += (events[mask | bit] - events[mask]) / (n * comb(n - 1, mask.bit_count()))
        pieces[name] = total
    np.testing.assert_allclose(sum(pieces.values()), events[-1] - events[0], atol=5e-15, rtol=0)
    return pieces


def hybrids(off, on, market, k):
    """Stable queues populate each slot. Both inputs must order the entire eligible set."""
    orders = (off, on)
    known = [x[market[x] >= 0] for x in orders]
    unknown = [x[market[x] < 0] for x in orders]
    by_market = [np.argsort(market[x], kind="stable") for x in known]
    # stable sorting order gives the bijection between first, second, ... item in each group
    known_lists = {}
    for s in (0, 1):
        known_lists[s, s] = known[s]
        change = np.empty_like(known[s])
        change[by_market[s]] = known[1 - s][by_market[1 - s]]
        known_lists[s, 1 - s] = change
    ans = np.empty((16, k), np.int32)
    for mask in range(16):
        pattern = market[orders[mask & 1][:k]] >= 0
        count = int(pattern.sum())
        ans[mask, pattern] = known_lists[(mask >> 1) & 1, (mask >> 2) & 1][:count]
        ans[mask, ~pattern] = unknown[(mask >> 3) & 1][: k - count]
    np.testing.assert_array_equal(ans[0], off[:k])
    np.testing.assert_array_equal(ans[-1], on[:k])
    return ans


def rank_changes(matrix, condition, k):
    """Fixed slots in each direction. Fast path for many placebo partitions."""
    off, on = matrix
    groups = [condition[x] for x in matrix]
    known = [np.flatnonzero(g >= 0) for g in groups]
    indices = [loc[np.argsort(g[loc], kind="stable")] for loc, g in zip(known, groups)]
    hybrids = np.stack([off[:k], on[:k]])
    for i in range(2):
        valid = indices[i] < k
        hybrids[i, indices[i][valid]] = matrix[1 - i][indices[1 - i][valid]]
    return hybrids


def ranked_games(orders, market, labels, ks):
    k = max(ks)
    items = hybrids(*orders, market, k)
    discount = 1 / np.log2(np.arange(k) + 2)
    dcgs = np.cumsum((labels[items] == 1) * discount, axis=1)
    ideal = np.cumsum(discount)
    return dcgs[:, np.array(ks) - 1] / ideal[np.minimum(ks, (labels == 1).sum()) - 1]


def end_blocks(h, sc, market, ref, total):
    """Five sums on disjoint directed source/target sets, including both unknown directions."""
    located = market >= 0
    warm = np.flatnonzero(sc.freq)
    out = np.zeros((5, *h.shape), np.float32)
    for u in range(h.shape[0]):
        hist = h.indices[h.indptr[u] : h.indptr[u + 1]]
        hist = hist[sc.freq[hist] > 0]
        if not len(hist):
            continue
        group = ref.codes[hist]
        if ref.target_groups:
            expected = np.zeros((len(hist), len(market)), np.float32)
            expected[:, warm] = ref.table[group][:, ref.codes[warm]]
        else:
            expected = ref.table[group].toarray()
        delta = sc.negative[hist].toarray() - expected
        for j, src in enumerate(hist):
            if located[src]:
                same = market == market[src]
                out[0, u, same] += delta[j, same]
                other = located & ~same
                out[1, u, other] += delta[j, other]
                out[3, u, ~located] += delta[j, ~located]
            else:
                out[2, u, located] += delta[j, located]
                out[4, u, ~located] += delta[j, ~located]
    np.testing.assert_allclose(out.sum(0), total, atol=2e-7, rtol=1e-5)
    return out


def edge_games(h, sc, market, projection, base, on, total, beta, labels, ks):
    pieces = end_blocks(h, sc, market, projection, total)
    outcomes = []
    for mask in range(32):
        chosen = [i for i in range(5) if mask & (1 << i)]
        # Pin the complete switch to the original accumulation order.
        scores = on if mask == 31 else base + np.float32(beta) * pieces[chosen].sum(0)
        outcomes.append(rank(scores, labels, ks))
    return np.stack(outcomes)


def summarize_game(game, names, tag, field, ks):
    contribution = marginal(game, names)
    rows = []
    for j, k in enumerate(ks):
        for i, name in enumerate(names):
            first = game[1 << i, :, j] - game[0, :, j]
            last = game[-1, :, j] - game[(len(game) - 1) ^ (1 << i), :, j]
            rows.append(
                {
                    "switch": tag,
                    "game": field,
                    "factor": name,
                    "k": k,
                    "first": first.mean(),
                    "last": last.mean(),
                    **paired(contribution[name][:, j]),
                }
            )
    return rows


def decompose(sc, market, fold, d, args, tag, ks=KS):
    a, gamma, beta, projection = args
    games, entries = [], []
    offset = 0
    for p, e, _, _, labels, m, degree in components(sc, fold, d, 1.0):
        h = fold.h[offset : offset + len(p)]
        off = p + np.float32(a) * e + np.float32(gamma) * degree
        on = off + np.float32(beta) * (m - degree)
        if tag == "M-D":
            difference = m - degree
        else:
            q = projection.score(h)
            difference = m - q
            off = off + np.float32(beta) * (q - degree)
        edges = edge_games(h, sc, market, projection, off, on, difference, beta, labels, ks)
        ranks = []
        for u, target in enumerate(labels):
            ids = np.flatnonzero(target != -2)
            rankings = [ids[np.argsort(-s[u, ids], kind="stable")] for s in (off, on)]
            ranks.append(ranked_games(rankings, market, target, ks))
        rank_events = np.stack(ranks, axis=1)
        np.testing.assert_allclose(edges[[0, -1]], rank_events[[0, -1]], atol=1e-12, rtol=0)
        entries.append(rank_events)
        games.append(edges)
        offset += len(p)
    return np.concatenate(entries, axis=1), np.concatenate(games, axis=1)


def main():
    sc, market, d, (a, gamma) = yelp_basis()
    fold = yelp_cohorts()[1]
    degree_code = np.full(len(sc.freq), -1, np.int32)
    degree_code[sc.warm] = sc.codes
    q = group_branch(sc, groups_for("exact", sc.freq, market), weighted=False).groups
    results = []
    for tag, ref in (("M-D", GroupTable(degree_code, d.astype(np.float32), True)), ("M-Q", q)):
        rank_events, edge_events = decompose(sc, market, fold, d, (a, gamma, 1.75, ref), tag)
        results += summarize_game(rank_events, RANK_BITS, tag, "ranking", KS)
        results += summarize_game(edge_events, EDGE_BITS, tag, "pairs", KS)
        save_arrays(WORK / "0" / f"attribution-{tag}.npz", rank=rank_events, edges=edge_events)
        print(tag, (rank_events[-1] - rank_events[0]).mean(0))
    write_rows(OUT / "development/attribution.csv", results)


if __name__ == "__main__":
    main()
