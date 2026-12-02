#!/usr/bin/env bash
set -euo pipefail

repo=$(cd -- "$(dirname -- "$0")/../.." && pwd)
upstream="$repo/third_party/LightGCN-PyTorch"
revision=$(cat "$repo/environments/lightgcn/upstream.rev")
python="$repo/environments/lightgcn/.venv/bin/python"
mkdir -p "$repo/artifacts/layer-matches"
run_dir=$(mktemp -d "$repo/artifacts/layer-matches/lastfm.XXXXXX")
echo "LastFM diagnostic in $run_dir"
git -C "$upstream" archive "$revision" code data/lastfm/data1.txt data/lastfm/trustnetwork.txt | tar -x -C "$run_dir"
# Upstream evaluates periodically. Give it only the exploratory users' test interactions.
git -C "$upstream" show "${revision}:data/lastfm/test1.txt" | awk '($1 - 1) % 5 == 0' > "$run_dir/data/lastfm/test1.txt"

export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export XDG_CACHE_HOME="$run_dir/cache"
cd "$run_dir/code"
"$python" -B -u main.py --dataset lastfm --model lgn --seed 2020 --layer 1 --recdim 64 \
    --epochs 30 --lr 0.001 --decay 0.0001 --bpr_batch 2048 --dropout 0 --load 0 \
    --topks '[10]' --testbatch 64 --tensorboard 0 --multicore 0 > "$run_dir/train.log" 2>&1
"$python" -B "$repo/experiments/layer-matches/lastfm_probe.py" checkpoints/lgn-lastfm-1-64.pth.tar \
    --data-dir "$run_dir/data/lastfm" | tee "$run_dir/probe.txt"
