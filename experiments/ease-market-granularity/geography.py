"""Identity and missing-location controls on the previously used Yelp development fold."""

import argparse

import numpy as np
from arms import group_branch, groups_for, permute_markets, pool_small
from common import KS, OUT, save_arrays, yelp_cohorts
from context import context, features
from markets import seed_for
from metrics import paired, rank, sweep
from placebos import N_PERM
from study import write_rows
from tables import source_mean
from worlds import WORK
from yelp_probe import SLOPES


def mapped(ctx, held):
    """Same inputs, mapped competitors only, with and without unlocated-source residuals."""
    sc = ctx.sc
    source = ctx.market >= 0
    q = group_branch(sc, ctx.encoder.codes("exact"), weighted=False)
    broad = group_branch(sc, ctx.encoder.codes("backoff"))
    records = {}
    offset = 0
    for h, y, _, _, d, m, off in features(ctx, held):
        labels = y.copy()
        labels[:, ~source] = -2
        known_input = h.multiply(source).tocsr()
        known_input.eliminate_zeros()
        real_m = (known_input @ sc.negative).toarray()
        native_counts = (known_input[:, sc.warm] @ sc.degree_hist.T).toarray()
        known_ref = np.zeros_like(m)
        known_ref[:, sc.warm] = (native_counts @ ctx.degree.astype(np.float32))[:, sc.codes]
        exact = q.score(h)
        plain = broad.score(h)
        values = {
            "background": off,
            "all_sources": off + 1.75 * (m - d),
            "known_sources": off + 1.75 * (real_m - known_ref),
            "exact": off + 1.75 * (exact - d),
            "coarse": off + 1.75 * (plain - d),
            "known_identity_only": off + 1.75 * ((exact - d) + (real_m - q.score(known_input))),
        }
        for key, score in values.items():
            if key not in records:
                records[key] = np.empty((len(held.sample), len(KS)))
            records[key][offset : offset + h.shape[0]] = rank(score, labels)
        offset += h.shape[0]
    size = held.y[:, source].getnnz(axis=1)
    contrasts = [
        ("all_sources", "background"),
        ("known_sources", "background"),
        ("all_sources", "known_sources"),
        ("all_sources", "exact"),
        ("known_identity_only", "exact"),
        ("all_sources", "coarse"),
    ]
    rows = []
    for a, b in contrasts:
        for j, k in enumerate(KS):
            for name, ids in (("all", np.ones(len(size), bool)), ("with_mapped_target", size > 0)):
                rows.append(
                    {
                        "population": name,
                        "k": k,
                        "added": a,
                        "reference": b,
                        **paired(records[a][ids, j], records[b][ids, j]),
                    }
                )
    write_rows(OUT / "development/mapped.csv", rows)
    save_arrays(WORK / "0/mapped.npz", **records)


def information(ctx, held):
    """Exact class averages are projections in coefficient space, not in ranking space."""
    matrix = ctx.sc.negative
    codes = ctx.encoder.codes("exact")
    q = source_mean(matrix, codes, np.ones(len(codes), float))
    sizes = np.bincount(codes[codes >= 0])
    sums = matrix.power(2).sum(dtype=float)
    entries = q.table.tocoo(copy=False)
    num = sizes[entries.row] - (entries.row == codes[entries.col])
    q_energy = np.dot(num, entries.data.astype(float) ** 2)
    from references import pair_counts
    from tables import empirical_cell_mean

    a = empirical_cell_mean(matrix, codes)
    a_energy = np.sum(pair_counts(sizes) * a.table.astype(float) ** 2)
    support = matrix.tocoo(copy=False)
    src = ctx.market[support.row]
    dst = ctx.market[support.col]
    incidence = (held.h.T @ held.h).tocsr()
    usage = (
        held.h.getnnz(axis=0)[support.row] - np.asarray(incidence[support.row, support.col]).ravel()
    )
    term = usage * support.data
    rows = []
    masks = {
        "known_same": (src >= 0) & (src == dst),
        "known_different": (src >= 0) & (dst >= 0) & (src != dst),
        "unknown_to_known": (src < 0) & (dst >= 0),
        "known_to_unknown": (src >= 0) & (dst < 0),
        "unknown_to_unknown": (src < 0) & (dst < 0),
    }
    assert np.all(sum(v.astype(np.int8) for v in masks.values()) == 1)
    for key, mask in masks.items():
        rows.append(
            {
                "endpoints": key,
                "edges": int(mask.sum()),
                "raw_l1": support.data[mask].sum(dtype=float),
                "raw_squares": np.sum(support.data[mask].astype(float) ** 2),
                "eligible_exposure": usage[mask].sum(),
                "eligible_l1": term[mask].sum(),
                "eligible_l1_share": term[mask].sum() / term.sum(),
            }
        )
    write_rows(OUT / "development/edge-inventory.csv", rows)
    write_rows(
        OUT / "development/orthogonal.csv",
        [
            {
                "matrix": sums,
                "cell": a_energy,
                "candidate_identity": q_energy - a_energy,
                "source_identity": sums - q_energy,
            }
        ],
    )


def label_controls(ctx, screen, held):
    """A single common catalog permutation across all users for each replicate."""
    sc = ctx.sc
    rows = []
    for i in range(-1, N_PERM):
        market = ctx.market if i < 0 else permute_markets(ctx.market, sc.freq, seed_for(50, i))
        for key in ("exact", "backoff"):
            groups = groups_for("exact" if key == "exact" else "both", sc.freq, market)
            if key == "backoff":
                groups = pool_small(groups, sc.freq)
            candidates = group_branch(sc, groups, weighted=key != "exact")
            chosen = []
            for h, y, _, _, d, _, off in features(ctx, screen):
                chosen.append(sweep(off, candidates.score(h) - d, SLOPES, y)[:, :, 0])
            avg = np.concatenate(chosen).mean(0)
            b = SLOPES[max(range(len(avg)), key=lambda j: (avg[j], -abs(SLOPES[j])))]
            outcomes = []
            for h, y, _, _, d, _, off in features(ctx, held):
                outcomes.append(sweep(off, candidates.score(h) - d, [0, 1.75, b], y)[:, :, 0])
            v = np.concatenate(outcomes)
            rows.append(
                {
                    "replicate": i,
                    "table": key,
                    "screen_beta": b,
                    "frozen_gain": (v[:, 1] - v[:, 0]).mean(),
                    "selected_gain": (v[:, 2] - v[:, 0]).mean(),
                    "share_changed": np.mean(
                        market[ctx.market >= 0] != ctx.market[ctx.market >= 0]
                    ),
                }
            )
            write_rows(OUT / "development/label-projection.csv", rows)
        print("Projection placebo", i, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labels", action="store_true")
    args = parser.parse_args()
    model = context("yelp")
    screen, held = yelp_cohorts()
    if args.labels:
        label_controls(model, screen, held)
    else:
        mapped(model, held)
        information(model, held)
