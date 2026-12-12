"""Use development profiles to locate a large dependence on the source of cluster labels."""

import argparse
from collections import defaultdict

import numpy as np
from cohorts import RESULT, sample
from fits import BASE, load_model, merge
from scorers import multiplication, queries

# isort: split
from alternatives import drop_small_cells
from arms import permute_markets
from geo_cohorts import training
from metrics import rank, sweep
from study import write_rows
from tables import source_mean, subtract_at_support


def groups_for(sc, block):
    market = training("fsq")[1]
    with np.load(BASE / f"{block}-intact-groups.npz") as f:
        yield "original", f["fixed"]
        yield "intact", f["fresh"]
    with np.load(BASE / f"{block}-fragmented-groups.npz") as f:
        yield "fragmented", f["fresh"]
    yield "market", merge(sc.freq, market)
    with np.load(BASE / "original-labels.npz") as f:
        shuffled = permute_markets(f["fixed"], sc.freq, 82672 + block)
    yield "shuffled", merge(sc.freq, shuffled)


def coherence(codes, freq, market):
    ids = np.flatnonzero(codes >= 0)
    d = freq[ids].astype(float)
    g = codes[ids]
    joint = g * (market.max() + 1) + market[ids]
    total = np.bincount(g, weights=d)
    cell = np.bincount(joint, weights=d)
    numerator = cell @ cell - d @ d
    denominator = total @ total - d @ d
    return numerator / denominator


def table_state(sc, codes, market):
    q = source_mean(sc.negative, codes, sc.freq)
    g = source_mean(sc.negative, codes, sc.freq, sc.positive)
    assert np.array_equal(q.table.indptr, g.table.indptr) and np.array_equal(
        q.table.indices, g.table.indices
    )
    z0 = subtract_at_support(g, sc.positive)
    boost = 1 - q.table.data / g.table.data
    targets = g.table.indices
    rows = np.repeat(np.arange(g.table.shape[0]), np.diff(g.table.indptr))
    weights = np.bincount(codes[codes >= 0], weights=sc.freq[codes >= 0])[rows]
    weight = (weights - np.where(rows == codes[targets], sc.freq[targets], 0)) * g.table.data
    info = {
        "coherence": coherence(codes, sc.freq, market),
        "groups": int(codes.max() + 1),
        "max_group": int(np.bincount(codes[codes >= 0]).max()),
        "active": g.table.nnz,
        "amplification": weight.sum() / (weight @ (1.0 - boost)),
        "weighted_gt_2": weight[boost > 0.5].sum() / weight.sum(),
        "weighted_gt_10": weight[boost > 0.9].sum() / weight.sum(),
        "mean_mass_g": weight.sum() / sc.freq.sum(),
        "mean_mass_q": (weight @ (1.0 - boost)) / sc.freq.sum(),
    }
    strict = drop_small_cells(
        sc, source_mean(sc.negative, codes, sc.freq, sc.positive), sc.positive
    )
    info["strict_remaining"] = strict.table.nnz / g.table.nnz
    return q, g, z0, strict, info


def probe(block, arms):
    f = sample("validation")
    market = training("fsq")[1]
    rows = []
    slopes = (0.0625, 0.25, 1.0, 4.0, 16.0, 64.0, 256.0)
    for arm in arms:
        sc, _ = load_model(block, arm)
        for label, codes in groups_for(sc, block):
            q, g, penalty, strict, info = table_state(sc, codes, market)
            records = defaultdict(list)
            for a, b, h, y in queries(f, 2):
                # Only the first two-item history for speed in this exploratory probe.
                if h.shape[0] == 0:
                    continue
                if len(records["baseline"]) > a // 32:
                    continue
                p = multiplication(h, sc.positive)
                z = g.score(h)
                records["baseline"].append(rank(p, y, (100,))[:, 0])
                records["ordinary"].append(rank(p + q.score(h), y, (100,))[:, 0])
                records["corrected"].append(
                    rank(p + z - multiplication(h, penalty), y, (100,))[:, 0]
                )
                records["strict"].append(rank(p + strict.score(h), y, (100,))[:, 0])
                for j, v in enumerate(sweep(p, z, slopes, y)[:, :, 0].T):
                    records["G" + str(slopes[j])].append(v)
            assert len(np.concatenate(records["baseline"])) == len(f.ids)
            entry = dict(
                block=block,
                arm=arm,
                group=label,
                **info,
                **{k: np.concatenate(v).mean() for k, v in records.items()},
            )
            rows.append(entry)
            print(
                block,
                arm,
                label,
                *[
                    round(float(entry[k]), 5)
                    for k in (
                        "coherence",
                        "amplification",
                        "weighted_gt_10",
                        "baseline",
                        "ordinary",
                        "corrected",
                        "strict",
                        "G1.0",
                    )
                ],
                flush=True,
            )
    write_rows(RESULT / f"probe-{block}.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("blocks", nargs="+", type=int)
    for b in p.parse_args().blocks:
        probe(b, ("fragmented", "intact"))
