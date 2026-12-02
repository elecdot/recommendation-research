#!/usr/bin/env bash
set -euo pipefail

repo=$(cd -- "$(dirname -- "$0")/../.." && pwd)
revision=${1:-993873d}
root="$repo/artifacts/layer-matches/independent-$revision"
mkdir -p "$root/source"
if [[ ! -e "$root/source/agents/layer-matches/nominate.py" ]]; then
    git -C "$repo" archive "$revision" agents/layer-matches environments/lightgcn/upstream.rev | tar -xf - -C "$root/source"
    mkdir -p "$root/source/third_party"
    ln -s "$repo/third_party/LightGCN-PyTorch" "$root/source/third_party/LightGCN-PyTorch"
fi
study="$root/source/agents/layer-matches"
engine="$repo/environments/lightgcn/.venv/bin/python"
export LAYER_MATCHES_ARTIFACTS="$root/objects" LAYER_MATCHES_FREEZE_DIR="$root/frozen" LAYER_MATCHES_RESULTS="$root/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run() { "$engine" -B "$study/$1.py" "${@:2}"; }
run data lastfm
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run retrieval lastfm --parts cal select
run train lastfm --device cuda --depths 1 --seeds 2020 --steps 7000
run hard_items lastfm --device cuda
for program in search extended routing exposure nodepool tagpool; do run "$program" lastfm 1 2020; done
run refit lastfm --device cuda --depths 1 --seeds 2020 --modes bpr distill hard hard-standard
run refine lastfm --device cuda --depths 1 --seeds 2020
run postcompile lastfm 1 2020
run nominate lastfm 1 2020
run compact_profile lastfm 1 2020 --phase fit
run replication seal
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run retrieval lastfm --parts test
run confirm lastfm 1 2020 --part test --sizes 256
echo "Independent LastFM evidence in $root"
