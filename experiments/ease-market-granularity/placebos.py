"""How far can an arbitrary label partition explain the geographical rank decomposition?"""

import numpy as np
from arms import permute_markets
from attribution import RANK_BITS, marginal, ranked_games
from common import OUT, save_arrays, yelp_cohorts
from markets import seed_for
from range_rank import components
from study import write_rows
from worlds import WORK
from yelp_probe import yelp_basis

N_PERM = 24


def unlabelled_positions(market, octave, off, on):
    """Exchange labels only among known, eligible candidates at the same cut opportunity."""
    ids = off[market[off] >= 0]
    status = octave.copy() * 4
    status[off[:100]] += 1
    status[on[:100]] += 2
    sorted_ids = ids[np.argsort(status[ids], kind="stable")]
    return np.split(sorted_ids, 1 + np.flatnonzero(np.diff(status[sorted_ids])))


def check_positions(market, swapped, groups):
    assert np.array_equal(market < 0, swapped < 0)
    for ids in groups:
        np.testing.assert_array_equal(np.sort(market[ids]), np.sort(swapped[ids]))


def main():
    sc, market, d, (a, gamma) = yelp_basis()
    fold = yelp_cohorts()[1]
    perms = [permute_markets(market, sc.freq, seed_for(50, i)) for i in range(N_PERM)]
    octave = np.zeros_like(sc.freq)
    octave[sc.warm] = 1 + np.floor(np.log2(sc.freq[sc.warm])).astype(int)
    games = np.empty((1 + 2 * N_PERM, 16, len(fold.sample)))
    moved = np.zeros(len(games), float)
    offset = 0
    for p, e, _, _, y, m, n in components(sc, fold, d, 1.0):
        off = p + np.float32(a) * e + np.float32(gamma) * n
        on = off + np.float32(1.75) * (m - n)
        for j, target in enumerate(y):
            u = offset + j
            ids = np.flatnonzero(target != -2)
            orders = [ids[np.argsort(-s[j, ids], kind="stable")] for s in (off, on)]
            games[0, :, u] = ranked_games(orders, market, target, (100,))[:, 0]
            strata = unlabelled_positions(market, octave, *orders)
            for i, permutation in enumerate(perms):
                games[1 + i, :, u] = ranked_games(orders, permutation, target, (100,))[:, 0]
                rng = np.random.default_rng(seed_for(51, i, u))
                matched = market.copy()
                for loc in strata:
                    matched[loc] = rng.permutation(market[loc])
                if i == 0 and u % 50 == 0:
                    check_positions(market, matched, strata)
                games[1 + N_PERM + i, :, u] = ranked_games(orders, matched, target, (100,))[:, 0]
                for idx, labels in ((i + 1, permutation), (i + 1 + N_PERM, matched)):
                    moved[idx] += np.mean(labels[ids] != market[ids])
        offset += len(y)
        if offset % 256 == 0:
            print("Label controls", offset, flush=True)
    np.testing.assert_allclose(np.ptp(games[:, [0, -1]], axis=0), 0, atol=0)
    with np.load(WORK / "0/attribution-M-D.npz") as previous:
        np.testing.assert_allclose(games[0], previous["rank"][:, :, 1], atol=1e-12, rtol=0)
    save_arrays(WORK / "0/market-placebos.npz", outcomes=games, movement=moved / len(fold.sample))
    rows = []
    for j, values in enumerate(games):
        label = "actual" if j == 0 else ("same_degree" if j <= N_PERM else "same_opportunity")
        effects = marginal(values, RANK_BITS)
        rows.append(
            {
                "kind": label,
                "replicate": (j - 1) % N_PERM if j else -1,
                "label_change": moved[j] / len(fold.sample),
                **{q: v.mean() for q, v in effects.items()},
                "identity_first": (values[4] - values[0]).mean(),
                "identity_last": (values[15] - values[11]).mean(),
            }
        )
    write_rows(OUT / "development/market-placebos.csv", rows)


if __name__ == "__main__":
    main()
