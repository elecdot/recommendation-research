"""Sequential GPU adaptation jobs for both representation families."""

import argparse
import gc

import torch

from data import CORPORA, SEEDS
from qat import run
from train import model_dir


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", choices=CORPORA, nargs="+")
    parser.add_argument("--device", choices=("cpu","cuda"), default="cuda")
    parser.add_argument("--depths", type=int, nargs="+", default=[1,3])
    parser.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    parser.add_argument("--ready", action="store_true", help="process the nominations already present")
    parser.add_argument("--modes",nargs="+",choices=("bpr","distill","hard","hard-standard"),default=["bpr","distill"])
    args = parser.parse_args()
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32 = False
    for depth in args.depths:
        for seed in args.seeds:
            for dataset in args.datasets:
                folder = model_dir(dataset, depth, seed)
                if args.ready and not (folder / "search-48.json").is_file():
                    print("pending nominations", dataset, depth, seed, flush=True)
                    continue
                run(dataset, depth, seed, args.device, [24,48],args.modes)
                gc.collect()
                if args.device == "cuda":
                    torch.cuda.empty_cache()
