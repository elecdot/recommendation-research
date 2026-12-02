#!/usr/bin/env bash
set -euo pipefail

study=$(cd -- "$(dirname -- "$0")" && pwd)
repo=$(cd -- "$study/../.." && pwd)
cd "$repo"
historical="$repo/environments/lightgcn/.venv/bin/python"
shared="$repo/.venv/bin/python"
device=${LAYER_MATCHES_DEVICE:-cuda}
workers=${LAYER_MATCHES_JOBS:-3}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
datasets=(lastfm gowalla yelp2018 amazon-book)
run() { "$historical" -B "$study/$1.py" "${@:2}"; }
sweep() { run sweep "$1" "${datasets[@]}" --jobs "$workers" "${@:2}"; }

data() {
    run data "${datasets[@]}"
    OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run retrieval "${datasets[@]}" --parts cal select
    run hard_items "${datasets[@]}" --device "$device"
    OPENBLAS_NUM_THREADS=2 run temporal_data
    music_source=${LAYER_MATCHES_MUSIC_SOURCE:-"$repo/artifacts/layer-matches/study/music-source/lastfm_360k.hdf5"}
    uv run --locked --with h5py==3.16.0 python "$study/music_data.py" --source "$music_source"
    OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run music inventories
    run music hard --device "$device"
}
backbones() {
    run train "${datasets[@]}" retail-time --depths 1 3 --seeds 2020 2027 2034 --steps 7000 --device "$device"
    run train yelp2018 amazon-book --depths 3 --seeds 2041 2048 2055 --steps 7000 --device "$device"
    run music train --device "$device"
    "$shared" -B "$study/records.py"
}
development() {
    sweep search
    sweep extended
    sweep routing
    sweep exposure --part select
    sweep nodepool
    sweep tagpool
    sweep mechanism --part select
    sweep spectrum --seeds 2020 --part select
    run pilot_followup
    run depth_residual develop --device "$device"
    run music develop
}
adaptation() {
    run refit "${datasets[@]}" --device "$device" --modes bpr distill hard hard-standard
    run fourqat "${datasets[@]}" --device "$device"
    run refine "${datasets[@]}" --device "$device"
    sweep postcompile
    run depth_residual adapt --device "$device"
    run music adapt --device "$device"
}
published() {
    run source_check
    for dim in 32 96; do
        run train "${datasets[@]}" --depths 2 --seeds 2020 --dim "$dim" --steps 7000 --device "$device"
    done
    run published lastfm gowalla --depths 1 3 --dims 64 --seeds 2020 --device "$device"
    run published "${datasets[@]}" --depths 2 --dims 32 96 --seeds 2020 --device "$device"
}
nominations() {
    if [[ -z "${LAYER_MATCHES_FREEZE_DIR:-}" ]]; then
        export LAYER_MATCHES_VERIFY_FREEZE=1
        sweep nominate --verify
    else
        sweep nominate
    fi
    sweep profile --part select
    run catalog_reselect fit --device cpu
    run catalog_reselect fit --device cpu --inventory 1024
    run catalog_pq fit --device cpu
    run cloud_fusion fit
    run depth_residual freeze
    run depth_compile fit
    run query_readout fit --device "$device"
    run music freeze
    run temporal fit
    run published_eval fit "${datasets[@]}"
    if [[ -n "${LAYER_MATCHES_FREEZE_DIR:-}" ]]; then "$shared" -B "$study/replication.py" seal; fi
}
confirmation() {
    if [[ "${LAYER_MATCHES_REPLAY:-0}" != 1 ]]; then
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run retrieval "${datasets[@]}" --parts test
        OPENBLAS_NUM_THREADS=2 run temporal_data --test-inventory
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run disjoint inventories
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run disjoint inventories --size 1024
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run cloud_fusion inventories
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run depth_compile inventories
        OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=2 run music test-inventory
    fi
    sweep confirm --part test
    sweep profile --part test
    sweep mechanism --part test
    sweep exposure --part test
    sweep spectrum --seeds 2020 --part test
    run catalog "${datasets[@]}" --device "$device"
    run disjoint evaluate
    run menu_replication evaluate
    run cloud_fusion test
    run cloud_fusion test --cohort earlier
    run depth_residual test
    run depth_compile test
    run query_readout test
    run music test
    run catalog_reselect test --device "$device"
    run catalog_reselect test --device "$device" --inventory 1024
    run catalog_pq test --device "$device"
    run temporal test
    run temporal_inventory --device "$device"
    run published_eval test "${datasets[@]}"
}
analysis() {
    if [[ "${LAYER_MATCHES_REPLAY:-0}" == 1 ]]; then run pilot_followup; fi
    "$shared" -B "$study/records.py"
    for domain in external development; do
        OPENBLAS_NUM_THREADS=4 "$shared" -B "$study/inference.py" --domain "$domain"
    done
    OPENBLAS_NUM_THREADS=4 "$shared" -B "$study/companion.py"
    OPENBLAS_NUM_THREADS=4 run disjoint analyze
    OPENBLAS_NUM_THREADS=4 run menu_replication analyze
    OPENBLAS_NUM_THREADS=4 run cloud_fusion analyze
    OPENBLAS_NUM_THREADS=4 run cloud_fusion analyze --cohort earlier
    OPENBLAS_NUM_THREADS=4 run target_shift
    OPENBLAS_NUM_THREADS=4 run depth_residual analyze
    OPENBLAS_NUM_THREADS=4 run depth_compile analyze
    OPENBLAS_NUM_THREADS=4 run query_readout analyze
    OPENBLAS_NUM_THREADS=4 run music analyze
    OPENBLAS_NUM_THREADS=4 run catalog_reselect analyze
    OPENBLAS_NUM_THREADS=4 run catalog_reselect analyze --inventory 1024
    OPENBLAS_NUM_THREADS=4 run catalog_reselect curve
    OPENBLAS_NUM_THREADS=4 run catalog_pq analyze
    run packet_example --export
    run audit
}
figures() {
    if [[ -n "${LAYER_MATCHES_PLOT_PYTHON:-}" ]]; then
        "$LAYER_MATCHES_PLOT_PYTHON" -B "$study/figure.py"
    else
        uv run --locked --with matplotlib==3.10.8 python "$study/figure.py"
    fi
}
paper() { (cd "$study" && pandoc report.md --columns=160 --pdf-engine=xelatex -V geometry:margin=21mm -o report.pdf); }

case "${1:-all}" in
    all)
        export LAYER_MATCHES_ARTIFACTS=${LAYER_MATCHES_ARTIFACTS:-"$repo/artifacts/layer-matches/independent"}
        export LAYER_MATCHES_FREEZE_DIR="$LAYER_MATCHES_ARTIFACTS/frozen"
        export LAYER_MATCHES_RESULTS="$LAYER_MATCHES_ARTIFACTS/results"
        data; backbones; development; adaptation; published; nominations; confirmation; analysis; figures
        "$shared" -B "$study/replication.py" compare
        ;;
    replay)
        device=${LAYER_MATCHES_DEVICE:-cpu}
        archive=${2:-"$repo/artifacts/layer-matches/layer-matches-replay.tar.zst"}
        "$shared" -c 'import hashlib,json,sys; p,m=sys.argv[1:]; f=open(p,"rb"); assert hashlib.file_digest(f,"sha256").hexdigest()==json.load(open(m))["sha256"]' "$archive" "$study/results/replay-bundle.json"
        mkdir -p "$repo/artifacts/layer-matches"
        replay_dir=$(mktemp -d "$repo/artifacts/layer-matches/replay.XXXXXX")
        export LAYER_MATCHES_ARTIFACTS="$replay_dir" LAYER_MATCHES_REPLAY=1
        export LAYER_MATCHES_RESULTS="$replay_dir/results"
        unset LAYER_MATCHES_FREEZE_DIR
        tar --zstd -xf "$archive" -C "$replay_dir"
        confirmation; analysis; figures
        "$shared" -B "$study/replication.py" compare
        "$shared" -B "$study/replication.py" verify-results
        ;;
    data|backbones|development|adaptation|published|nominations|confirmation|analysis|figures|paper) "$1" ;;
    checks) run checks ;;
    *) echo "Unknown reproduction stage: $1" >&2; exit 2 ;;
esac
