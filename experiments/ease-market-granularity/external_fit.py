"""Fit empirical banks and conditional reference tables without any final data."""

import argparse
import time
from itertools import combinations
from statistics import median

import numpy as np
from common import CACHE, OUT, RIDGE, array_hash, digest, load, save_json
from geo_cohorts import PLATFORMS, load_cohort, training
from margins import digest_matrix
from nulls import fit_bank
from references import classes, draw_fit, pool, read_table
from scipy import sparse
from stability import profile_distance
from study import write_rows

RIDGES = (64, 128, 256, 512, 1024, 2048)


def empirical(name, ridge):
    root = CACHE / name
    path = root / f"bank-{ridge}.npz"
    manifest = OUT / name / f"fit-{ridge}.json"
    if manifest.exists():
        assert digest(path) == load(manifest)["bank_sha256"]
        return
    x, market = training(name)
    before = time.monotonic()
    model, info = fit_bank(x, ridge)
    seconds = time.monotonic() - before
    assert model.has_canonical_format and not np.count_nonzero(model.diagonal())
    assert model.nnz == np.count_nonzero(model.data)
    sparse.save_npz(path, model)
    save_json(
        manifest,
        {
            "platform": name,
            "ridge": ridge,
            "graph_sha256": digest_matrix(x),
            "market_sha256": array_hash(market),
            "bank_sha256": digest(path),
            "negative_mass": float(-model.data[model.data < 0].sum(dtype=float)),
            "fit_prune_csr_seconds": seconds,
            **info,
        },
    )
    print(name, ridge, info, flush=True)


def fetch(name, ridge=RIDGE):
    path = CACHE / name / f"bank-{ridge}.npz"
    if digest(path) != load(OUT / name / f"fit-{ridge}.json")["bank_sha256"]:
        raise ValueError("Bank checksum mismatch")
    return sparse.load_npz(path).tocsr()


def checks(x, market, h, p, folder, length, margin_chains, observed_chains):
    groups = classes(x.getnnz(axis=0), market)[1]
    all_seeds = margin_chains + observed_chains
    distance = profile_distance(x, market, h, p)
    late = distance(
        pool(folder, all_seeds, length, groups), pool(folder, all_seeds, length // 2, groups)
    )
    start = distance(
        pool(folder, margin_chains, length, groups), pool(folder, observed_chains, length, groups)
    )
    replicates = []
    for block in (margin_chains, observed_chains):
        for left, right in combinations(block, 2):
            replicates.append(
                distance(
                    read_table(folder / f"{left}-{length}.npz", groups),
                    read_table(folder / f"{right}-{length}.npz", groups),
                )
            )
    rows = []
    for key in late:
        noise = median(r[key] for r in replicates)
        rows.append(
            {
                "length": length,
                "statistic": key,
                "pooled_change": late[key],
                "start_gap": start[key],
                "same_start_noise": noise,
                "within_tolerance": max(late[key], start[key]) <= 1.5 * noise,
            }
        )
    return rows


def references(name, kind):
    folder = CACHE / name / f"reference-{kind}"
    x, market = training(name)
    if kind == "degree":
        market = np.zeros_like(market)
    study = 100 + 10 * PLATFORMS.index(name) + int(kind == "market")
    records = []
    # Same estimator as on Yelp. The diagnostic here uses two observed starts.
    margin_chains = tuple(range(4))
    observed_chains = (4, 5)
    h = load_cohort(name, "screen").h
    h = h[np.sort(np.random.default_rng(8745123).choice(h.shape[0], 128, False))]
    positive = fetch(name).maximum(0)
    rows = []
    for length in (64, 128, 256, 512):
        for chain in (*margin_chains, *observed_chains):
            start = "margins" if chain in margin_chains else "observed"
            records.append(draw_fit(x, market, folder, study, chain, length, start))
            print(name, kind, length, chain, "finished", flush=True)
        if length == 64:
            continue
        batch = checks(x, market, h, positive, folder, length, margin_chains, observed_chains)
        rows.extend(batch)
        ok = all(r["within_tolerance"] for r in batch if r["statistic"] in ("table", "score"))
        if ok:
            break
    assert len({r["graph_sha256"] for r in records}) == len(records)
    write_rows(OUT / name / f"{kind}-fits.csv", records)
    write_rows(OUT / name / f"{kind}-precision.csv", rows)
    groups = classes(x.getnnz(axis=0), market)[1]
    avg = pool(folder, margin_chains, length, groups)
    np.save(folder / "pooled.npy", avg)
    save_json(
        OUT / name / f"{kind}.json",
        {
            "length": length,
            "passed": ok,
            "study": study,
            "chains": margin_chains,
            "table_sha256": digest(folder / "pooled.npy"),
            "groups_sha256": array_hash(groups),
            "graph_sha256": digest_matrix(x),
        },
    )


def reference_table(name, kind):
    path = CACHE / name / f"reference-{kind}/pooled.npy"
    meta = load(OUT / name / f"{kind}.json")
    assert digest(path) == meta["table_sha256"]
    return np.load(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=PLATFORMS)
    parser.add_argument("--job", choices=("fits", "degree", "market", "all"), default="all")
    args = parser.parse_args()
    if args.job in ("fits", "all"):
        for ridge in RIDGES:
            empirical(args.platform, ridge)
    for kind in ("degree", "market"):
        if args.job in (kind, "all"):
            references(args.platform, kind)


if __name__ == "__main__":
    main()
