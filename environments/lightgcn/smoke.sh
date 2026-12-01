#!/usr/bin/env bash
set -euo pipefail

environment_dir="$(cd -- "$(dirname -- "$0")" && pwd)"
upstream="$environment_dir/../../third_party/LightGCN-PyTorch"
revision="$(cat "$environment_dir/upstream.rev")"
scratch="$(mktemp -d)"
trap 'rm -rf -- "$scratch"' EXIT

git -C "$upstream" archive "$revision" -- code | tar -x -C "$scratch"
dataset="$scratch/data/gowalla"
mkdir -p "$dataset"

# An odd number of users exercises the upstream evaluator's partial final batch.
for ((user_id = 0; user_id < 21; user_id++)); do
    printf '%d %d\n' "$user_id" "$(( user_id % 4 ))" >> "$dataset/train.txt"
    printf '%d %d\n' "$user_id" "$(( (user_id + 1) % 4 ))" >> "$dataset/test.txt"
done

cd "$scratch/code"
uv run --project "$environment_dir" --locked \
    env CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=1 XDG_CACHE_HOME="$scratch/cache" \
    python -B main.py --dataset gowalla --model lgn --seed 2020 \
    --layer 1 --recdim 4 --topks '[1]' --testbatch 2 --bpr_batch 32 \
    --epochs 1 --tensorboard 0 --load 0 --multicore 0

test -s "$dataset/s_pre_adj_mat.npz"
test -s checkpoints/lgn-gowalla-1-4.pth.tar
printf '%s\n' 'LightGCN CPU smoke check passed.'
