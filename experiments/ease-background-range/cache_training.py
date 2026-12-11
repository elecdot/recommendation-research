"""Reconstruct original 1% banks and references without evaluating new ranking rules."""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from scipy import sparse

from workspace import CACHE, DATA, OLD, digest, read, read_json, write_json
from evaluation_null import synthetic_graph
from margins import digest_matrix
from nulls import fit_bank, fit_null
from pure_null import INPUTS, seeds, source_digest


def rebuild(world):
    root = CACHE/f"world-{world:03d}"
    root.mkdir(parents=True, exist_ok=True)
    train = sparse.load_npz(DATA/"fit-full.npz").tocsr()
    margins = (train.getnnz(axis=1), train.getnnz(axis=0))
    del train
    orig = [r for r in read(OLD/"results/pure-null/fits.csv") if int(r["world"]) == world]
    assert len(orig) == 5
    old_run = next(r for r in read(OLD/"results/pure-null/runs.csv") if int(r["world"]) == world)
    assert source_digest() == old_run["code_sha256"]
    fits = []
    for i, old in enumerate(orig):
        assert int(old["fit"]) == i and int(old_run["length"]) == 128
        cached = root/f"fit-{i}.json"
        if cached.exists():
            rec = read_json(cached)
            assert rec["graph_sha256"] == old["graph_sha256"]
            assert all(digest(root/f) == h for f, h in rec["files"].items())
            fits.append(rec)
            continue
        seed = seeds(world, i, 2)
        assert seed == [int(old["start_seed"]), int(old["chain_seed"])]
        graph = synthetic_graph(*margins, *seed, 128)
        graph_hash = digest_matrix(graph)
        assert graph_hash == old["graph_sha256"]
        print(f"World {world}, fitting original graph {i}", flush=True)
        if i == 0:
            bank, fit = fit_bank(graph)
            files = ("train.npz", "bank.npz")
            sparse.save_npz(root/files[0], graph)
            sparse.save_npz(root/files[1], bank)
            del bank
        else:
            degree, mean, fit = fit_null(graph)
            files = (f"ref-{i}.npz",)
            np.savez_compressed(root/files[0], degree=degree, mean=mean)
        assert (int(old["retained"]), int(old["negative"])) == (fit["retained"], fit["negative"])
        np.testing.assert_allclose(float(old["cutoff"]), fit["cutoff"], rtol=1e-6, atol=0)
        rec = dict(world=world, fit=i, start_seed=seed[0], chain_seed=seed[1],
                   graph_sha256=graph_hash, cutoff=fit["cutoff"], retained=fit["retained"],
                   negative=fit["negative"], files={f: digest(root/f) for f in files})
        write_json(cached, rec)
        fits.append(rec)
    write_json(root/"bank-lock.json", {"world":world, "source":old_run["code_sha256"],
                                      "length":128, "fits":fits})
    print(f"World {world}, verified five fits", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worlds", nargs=2, type=int)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    # Only training inputs are opened in this step.
    assert digest(DATA/"fit-full.npz") == INPUTS["fit-full.npz"]
    batches = [(1, 2, 2, 3), (3, 24, 3, 2)] if args.worlds is None else [
        (*args.worlds, args.workers, int(os.environ.get("OPENBLAS_NUM_THREADS", 2)))]
    for first, last, workers, threads in batches:
        os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = str(threads)
        with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
            list(pool.map(rebuild, range(first, last+1)))
