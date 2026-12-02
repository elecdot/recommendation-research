"""Run independent per-checkpoint analyses with a bounded CPU worker count."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
import subprocess
import sys

from data import ART, CORPORA, FROZEN, HERE, SEEDS


def run(job):
    program, dataset, depth, seed, part, ready, verify = job
    folder = ART / dataset / f"L{depth}-d64-s{seed}"
    record = folder / "train.json"
    if not record.is_file() or json.loads(record.read_text())["config"]["maximum"] != 7000:
        if ready: return
        raise RuntimeError(f"Backbone still outstanding: {folder}")
    if ready and program in ("postcompile","nominate"):
        required=[f"qat-{r}-{f}-{m}.json" for r in (24,48) for f in ("layer","fused")
                  for m in ("bpr","distill","hard","hard-standard")]
        required += [f"{prefix}-{r}.json" for prefix in ("extended","exposure","routing","node","tagpool","refinement")
                     for r in (24,48)]
        if depth==3: required += [f"fourqat-{r}.json" for r in (24,48)]
        if program=="nominate": required += [f"postcompile-{r}.json" for r in (24,48)]
        if not all((folder/p).exists() for p in required): return
    if ready and program=="profile":
        if not all((FROZEN/f"{dataset}-L{depth}-s{seed}-{r}.json").exists() for r in (24,48)):return
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    script = "compact_profile" if program=="profile" else program
    command = [sys.executable, "-B", HERE / f"{script}.py", dataset, str(depth), str(seed)]
    if part and program=="profile":
        command.extend(["--phase","fit" if part=="select" else "test"])
    elif part:
        command.extend(["--part",part])
    if verify: command.append("--verify")
    subprocess.run(command, env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", choices=("search", "extended", "routing", "exposure", "nodepool", "tagpool", "postcompile", "mechanism", "spectrum", "nominate", "profile", "confirm"))
    parser.add_argument("datasets", choices=CORPORA, nargs="+")
    parser.add_argument("--depths", type=int, nargs="+", default=[1, 3])
    parser.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--part",choices=("select","test"))
    parser.add_argument("--ready",action="store_true")
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    if args.verify and args.program!="nominate": parser.error("--verify applies to nominations")
    if args.part and args.program not in ("mechanism","exposure","confirm","spectrum","profile"):
        parser.error("this program has no evaluation partition argument")
    jobs = [(args.program, name, depth, seed, args.part,args.ready,args.verify) for depth in args.depths
            for seed in args.seeds for name in args.datasets]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(run, jobs))
