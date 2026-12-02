"""Run independent per-checkpoint analyses with a bounded CPU worker count."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys

from data import ART, CORPORA, HERE, SEEDS


def run(job):
    program, dataset, depth, seed = job
    folder = ART / dataset / f"L{depth}-d64-s{seed}"
    record = folder / "train.json"
    if not record.is_file() or json.loads(record.read_text())["config"]["maximum"] != 7000:
        raise RuntimeError(f"Backbone still outstanding: {folder}")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    command = [sys.executable, "-B", HERE / f"{program}.py", dataset, str(depth), str(seed)]
    subprocess.run(command, env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", choices=("search", "extended", "routing", "nodepool", "mechanism", "confirm"))
    parser.add_argument("datasets", choices=CORPORA, nargs="+")
    parser.add_argument("--depths", type=int, nargs="+", default=[1, 3])
    parser.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args()
    jobs = [(args.program, name, depth, seed) for depth in args.depths
            for seed in args.seeds for name in args.datasets]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, jobs))
