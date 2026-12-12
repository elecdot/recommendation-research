"""Fit global EASE after market-conditional trades and retain native class means."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from common import CACHE, OUT, RIDGE, array_hash, save_arrays, yelp_train
from margins import digest_matrix
from markets import by_market, randomize, seed_for
from nulls import aggregate_blocks, fitted_blocks
from study import write_rows

YELP_REF = CACHE / "yelp/reference"
MARGIN_CHAINS = tuple(range(8))
OBSERVED_CHAINS = tuple(range(8, 12))


def classes(freq, market):
    warm = np.flatnonzero(freq)
    pairs, labels, sizes = np.unique(
        np.column_stack([market[warm], freq[warm]]), axis=0, return_inverse=True, return_counts=True
    )
    return warm, pairs, labels.astype(np.int32), sizes


def pair_counts(sizes):
    return sizes[:, None] * sizes[None, :] - np.diag(sizes)


def fit_reference(graph, market, ridge=RIDGE):
    warm, pairs, labels, _ = classes(graph.getnnz(axis=0), market)
    means, record = aggregate_blocks(
        fitted_blocks(graph[:, warm].tocsr(), ridge), labels, graph.shape[1]
    )
    return pairs, means.astype(np.float32), record


def read_table(path, groups):
    with np.load(path) as saved:
        np.testing.assert_array_equal(groups, saved["groups"])
        return saved["means"]


def pool(directory, chains, length, groups):
    total = np.zeros((len(groups), len(groups)), dtype=np.float64)
    for i in chains:
        total += read_table(directory / f"{i}-{length}.npz", groups)
    return (total / len(chains)).astype(np.float32)


def cooccurrence_counts(x, market):
    profiles = by_market(x, market).astype(np.int64)
    counts = (profiles.T @ profiles).toarray()
    counts[np.diag_indices_from(counts)] -= np.asarray(profiles.sum(axis=0)).ravel()
    return counts


def draw_fit(x, market, directory, study, chain, length, start, ridge=RIDGE):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{chain}-{length}.npz"
    seed = seed_for(study, chain)
    request = {
        "chain": chain,
        "start": start,
        "seed": seed,
        "length": length,
        "ridge": ridge,
        "input_sha256": digest_matrix(x),
        "labels_sha256": array_hash(market),
    }
    if path.exists():
        with np.load(path) as f:
            record = json.loads(str(f["record"]))
            if any(record[key] != val for key, val in request.items()):
                raise RuntimeError(f"Reference input mismatch in {path}")
            assert array_hash(f["means"]) == record["table_sha256"]
            return record
    graph, movement = randomize(x, market, seed, length, start=start)
    counts = cooccurrence_counts(graph, market)
    np.testing.assert_array_equal(counts, cooccurrence_counts(x, market))
    groups, means, info = fit_reference(graph, market, ridge)
    record = dict(
        **request,
        graph_sha256=digest_matrix(graph),
        table_sha256=array_hash(means),
        overlap=x.multiply(graph).nnz / x.nnz,
        attempts=sum(r["attempts"] for r in movement),
        changes=sum(r["changed"] for r in movement),
        edges_in_static_blocks=sum(r["edges"] for r in movement if r["changed"] == 0),
        same_market_pairs=int(np.trace(counts[1:, 1:])),
        different_market_pairs=int(counts[1:, 1:].sum() - np.trace(counts[1:, 1:])),
        any_unknown_pairs=int(counts.sum() - counts[1:, 1:].sum()),
        **info,
    )
    write_rows(directory / f"{chain}-{length}-blocks.csv", movement)
    save_arrays(path, groups=groups, means=means, record=json.dumps(record))
    return record


def run_yelp(chain, length):
    x, market = yelp_train()
    start = "margins" if chain in MARGIN_CHAINS else "observed"
    return draw_fit(x, market, YELP_REF, 10, chain, length, start)


def reference_jobs(length):
    for i in (*MARGIN_CHAINS, *OBSERVED_CHAINS):
        if i in (0, 1, 8, 9):
            yield i, 16
        for t in (64, 128, 256, 512):
            if t <= length:
                yield i, t


def main(args):
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn")) as pooler:
        futures = [pooler.submit(run_yelp, i, t) for i, t in reference_jobs(args.length)]
        records = []
        for job in as_completed(futures):
            info = job.result()
            records.append(info)
            print(
                f"Finished {len(records)}/{len(futures)}: chain {info['chain']}, length {info['length']}",
                flush=True,
            )
    assert len({r["graph_sha256"] for r in records}) == len(records)
    write_rows(
        OUT / "market-reference-fits.csv", sorted(records, key=lambda r: (r["chain"], r["length"]))
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, choices=(128, 256, 512), default=128)
    parser.add_argument("--workers", type=int, default=2)
    main(parser.parse_args())
