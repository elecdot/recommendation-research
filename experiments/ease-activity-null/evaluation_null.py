"""Build independent synthetic evaluation folds and check finite chains on profile margins."""

import argparse

import numpy as np
from curveball import checkpoints
from margins import check_margins, digest_matrix, realize, split_profiles
from nulls import OUT
from ranking import Fold, validation_cohorts
from scipy import sparse
from study import write_rows


def cohort_margins(fold):
    assert (
        fold.h.multiply(fold.y).nnz == 0
        and fold.dislikes.nnz == fold.known_dislikes.nnz == 0
    )
    union = (fold.h + fold.y).tocsr()
    return union.getnnz(axis=1), union.getnnz(axis=0), fold.h.getnnz(axis=1)


def synthetic_graph(rows, columns, start_seed, chain_seed, length):
    initial = realize(rows, columns, start_seed)
    ((_, _, graph),) = checkpoints(initial, chain_seed, [length])
    check_margins(graph, rows, columns)
    return graph


def make_fold(margins, seeds, length):
    rows, columns, history_sizes = margins
    union = synthetic_graph(rows, columns, *seeds[:2], length)
    h, y = split_profiles(union, history_sizes, seeds[2])
    empty = sparse.csr_matrix(h.shape, dtype=np.float32)
    return Fold(h, y, empty, empty, np.arange(len(rows))), {
        "initial_seed": seeds[0],
        "chain_seed": seeds[1],
        "mask_seed": seeds[2],
        "union_sha256": digest_matrix(union),
        "history_sha256": digest_matrix(h),
        "target_sha256": digest_matrix(y),
        "history_edges": h.nnz,
        "target_edges": y.nnz,
    }


def diagnostics(length):
    records = []
    checkpoints_to_keep = sorted({4, 16, 32, length})
    for cohort, fold in zip(("screen", "assessment"), validation_cohorts()):
        actual = (fold.h + fold.y).tocsr()
        rows, cols, _ = cohort_margins(fold)
        starts = [actual, realize(rows, cols, 61110)]
        top = np.argsort(-cols, kind="stable")[:100]
        gram_mask = np.triu_indices(len(top), 1)
        chains = {}
        for chain in range(4):
            origin = starts[chain // 2]
            for attempts, _, graph in checkpoints(
                origin, 61111 + chain, checkpoints_to_keep
            ):
                chains[chain, attempts // len(rows)] = graph
        for t in checkpoints_to_keep:
            for chain in range(4):
                origin, graph = starts[chain // 2], chains[chain, t]
                # Compare each chain's memory of its own starting graph to independent endpoints.
                overlaps = [
                    origin.multiply(chains[other, length]).nnz / graph.nnz
                    for other in range(4)
                    if other != chain
                ]
                sub = graph[:, top]
                pairs = (sub.T @ sub).toarray()[gram_mask]
                records.append(
                    {
                        "cohort": cohort,
                        "seed": 61111 + chain,
                        "start": ("observed", "margins")[chain // 2],
                        "length": t,
                        "origin_overlap": origin.multiply(graph).nnz / graph.nnz,
                        "independent_origin_overlap": np.mean(overlaps),
                        "top_pair_mean": pairs.mean(),
                        "top_pair_rms": np.sqrt((pairs**2).mean()),
                        "top_pair_max": int(pairs.max()),
                        "graph_sha256": digest_matrix(graph),
                    }
                )
        assert len({digest_matrix(chains[i, length]) for i in range(4)}) == 4
    write_rows(OUT / f"evaluation-chain-check-{length}.csv", records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=64)
    diagnostics(parser.parse_args().length)
