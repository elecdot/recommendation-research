"""Compare refitted degree tables across lengths, initial states and independent chains."""

import argparse
import json
from itertools import combinations, pairwise

import numpy as np
from curveball import checkpoints
from margins import digest_matrix, realize
from nulls import CACHE, DATA, OUT, fit_null
from scipy import sparse
from scoring import membership
from study import write_rows

CHAINS = {61101: "observed", 61102: "observed", 61103: "margins", 61104: "margins"}
EXTRA = {61121: "observed", 61122: "observed", 61123: "margins", 61124: "margins"}
LENGTHS = (4, 16, 32, 64)
ARCHIVE = CACHE / "chain-length"


def collect(x, lengths, chains, suffix):
    initial = realize(x.getnnz(axis=1), x.getnnz(axis=0), 61100)
    freq = x.getnnz(axis=0)
    expected_degree = np.unique(freq[freq > 0])
    records, tables = [], {}
    ARCHIVE.mkdir(parents=True, exist_ok=True)
    for seed, start in chains.items():
        origin = x if start == "observed" else initial
        missing = [t for t in lengths if not (ARCHIVE / f"{seed}-{t}.npz").exists()]
        for attempts, unchanged, graph in (
            checkpoints(origin, seed, missing) if missing else ()
        ):
            length = attempts // x.shape[0]
            print(
                f"Fitting chain {seed} from {start}, {length} attempted pairs per row",
                flush=True,
            )
            degree, mean, fit = fit_null(graph)
            metadata = dict(
                seed=seed,
                start=start,
                length=length,
                attempts=attempts,
                unchanged=unchanged,
                graph_sha256=digest_matrix(graph),
                **fit,
            )
            dest = ARCHIVE / f"{seed}-{length}.npz"
            temp = dest.with_suffix(".partial.npz")
            np.savez_compressed(
                temp, degree=degree, mean=mean, metadata=json.dumps(metadata)
            )
            temp.replace(dest)
        for length in lengths:
            with np.load(ARCHIVE / f"{seed}-{length}.npz") as saved:
                np.testing.assert_array_equal(saved["degree"], expected_degree)
                tables[seed, length] = saved["mean"]
                records.append(json.loads(str(saved["metadata"])))
        write_rows(OUT / f"chain-length-fits{suffix}.csv", records)
    return tables


def metrics(x):
    h = sparse.load_npz(DATA / "val-history.npz").tocsr()
    screen = np.sort(
        np.random.default_rng(78291).choice(h.shape[0], 1024, replace=False)
    )
    h = h[np.sort(np.random.default_rng(61105).choice(screen, 128, replace=False))]
    positive = sparse.load_npz(DATA / "selected-ridge-256-p01.npz").maximum(0)
    return table_distance(x, h, positive)


def table_distance(x, h, positive):
    freq = x.getnnz(axis=0)
    warm = np.flatnonzero(freq)
    _, codes, counts = np.unique(freq[warm], return_inverse=True, return_counts=True)
    pairs = counts[:, None] * counts[None, :] - np.diag(counts)
    profile = (h[:, warm] @ membership(codes, np.ones(len(codes), float)).T).toarray()
    cold_count = x.shape[1] - len(warm) - (h.getnnz(axis=1) - profile.sum(axis=1))
    eligible = np.column_stack([counts - profile, cold_count])
    p = (h @ positive).toarray()
    p[h.nonzero()] = -np.inf
    top = np.argsort(-p, kind="stable")[:, :100]
    groups = np.full(x.shape[1], len(counts))
    groups[warm] = codes
    near_top = np.stack(
        [np.bincount(groups[items], minlength=len(counts) + 1) for items in top]
    )

    def centered_scores(table):
        scores = np.column_stack([profile @ table, np.zeros(len(profile))])
        return scores - np.average(scores, axis=1, weights=eligible)[:, None]

    def distance(a, b):
        diff = a - b
        midpoint = (a + b) / 2

        def relative(w, numerator, denominator):
            if not np.any(w):
                return np.nan
            error, energy = np.sum(w * numerator**2), np.sum(w * denominator**2)
            if energy == 0:
                return 0.0 if error == 0 else np.inf
            return np.sqrt(error / energy)

        return {
            "table_rel_rms": relative(pairs, diff, midpoint),
            "rare_table_rel_rms": relative(pairs * (pairs <= 1000), diff, midpoint),
            "common_table_rel_rms": relative(pairs * (pairs > 1000), diff, midpoint),
            "score_rel_rms": relative(
                eligible, centered_scores(diff), centered_scores(midpoint)
            ),
            "top100_score_rel_rms": relative(
                near_top, centered_scores(diff), centered_scores(midpoint)
            ),
        }

    return distance


def compare_drift_directions(tables, lengths, distance):
    """Project independent blocks' 64-to-128 changes onto one another with a shared denominator."""
    before, after = lengths
    center = np.mean(list(tables.values()), axis=0)
    rows = []
    for start in ("both", "observed", "margins"):
        changes = []
        for block in (CHAINS, EXTRA):
            changes.append(
                np.mean(
                    [
                        tables[s, after] - tables[s, before]
                        for s in block
                        if start == "both" or block[s] == start
                    ],
                    axis=0,
                )
            )
        left, right = changes
        # Polarization uses differences whose midpoint is always center.
        radii = [
            distance(center + d / 2, center - d / 2)
            for d in (left, right, (left + right) / 2)
        ]
        for name in radii[0]:
            a, b, pooled = (r[name] for r in radii)
            cross = (4 * pooled**2 - a**2 - b**2) / 2
            rows.append(
                {
                    "start": start,
                    "metric": name,
                    "block_1_rms": a,
                    "block_2_rms": b,
                    "pooled_rms": pooled,
                    "normalized_inner_product": cross,
                    "cosine": cross / (a * b) if a * b else np.nan,
                }
            )
    write_rows(OUT / "chain-drift-alignment.csv", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--extend", type=int, help="additional checkpoint in pairs per row"
    )
    parser.add_argument(
        "--eight",
        action="store_true",
        help="pool eight independent chains at the two late lengths",
    )
    args = parser.parse_args()
    if args.eight and not args.extend:
        parser.error("--eight requires the late --extend length")
    lengths = (
        (args.extend // 2, args.extend)
        if args.eight
        else ((*LENGTHS, args.extend) if args.extend else LENGTHS)
    )
    chains = CHAINS | EXTRA if args.eight else CHAINS
    suffix = "-eight" if args.eight else ""
    x = sparse.load_npz(DATA / "fit-full.npz").tocsr()
    tables = collect(x, lengths, chains, suffix)
    distance = metrics(x)
    rows = []

    def record(comparison, left, right, a, b):
        rows.append(
            dict(comparison=comparison, left=left, right=right, **distance(a, b))
        )

    pooled = {t: np.mean([tables[s, t] for s in chains], axis=0) for t in lengths}
    for before, after in pairwise(lengths):
        record("pooled_length", before, after, pooled[before], pooled[after])
        for s in chains:
            record(
                "within_chain",
                f"{s}-{before}",
                f"{s}-{after}",
                tables[s, before],
                tables[s, after],
            )
    for t in lengths:
        for i, j in combinations(chains, 2):
            record("between_chain", f"{i}-{t}", f"{j}-{t}", tables[i, t], tables[j, t])
        starts = [
            np.mean([tables[s, t] for s in chains if chains[s] == start], axis=0)
            for start in ("observed", "margins")
        ]
        record("between_starts", f"observed-{t}", f"margins-{t}", *starts)
    write_rows(OUT / f"chain-length-distances{suffix}.csv", rows)
    if args.eight:
        compare_drift_directions(tables, lengths, distance)
    for row in rows:
        if row["comparison"] in ("pooled_length", "between_starts"):
            print(row, flush=True)


if __name__ == "__main__":
    main()
