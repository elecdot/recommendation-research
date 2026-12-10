#!/usr/bin/env bash
set -euo pipefail
study=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$study/../.." && pwd)
python="$root/.venv/bin/python"
export OPENBLAS_NUM_THREADS="${EASE_THREADS:-8}"
export OMP_NUM_THREADS="${EASE_THREADS:-8}"
cd "$root"

fit_grid() {
    local dataset="$1" fit="$2"
    shift 2
    local -a densities=(full p01)
    if [[ "$dataset" == ml-1m ]]; then densities=(full); fi
    "$python" -u "$study/study.py" validate "$dataset" "$fit" "$@" --densities "${densities[@]}"
    "$python" -u "$study/tuning.py" refine "$dataset" "$fit" "$@" --densities "${densities[@]}"
    "$python" -u "$study/tuning.py" finalists "$dataset" "$fit" "$@" --densities "${densities[@]}"
}

case "${1:-check}" in
    fetch) "$python" "$study/fetch.py" ;;
    prepare)
        "$python" "$study/data.py" ml-1m ml-20m
        "$python" "$study/author_data.py" beer yelp
        (cd "$study" && "$python" -c 'from data import record_splits; record_splits()')
        ;;
    validate)
        fit_grid ml-20m full 125 500 1000 2000 8000
        fit_grid yelp full 32 64 128 256 512 1024 2048
        fit_grid beer full 8 32 64 128 512 2048 8192
        fit_grid ml-1m full 50 200 500 1250 3125
        fit_grid ml-1m cap8 5 20 80 320 1280
        fit_grid ml-1m matched 5 20 80 320 1280
        "$python" "$study/study.py" freeze
        ;;
    controls)
        "$python" "$study/paths.py" val
        "$python" "$study/beer_utility.py" val
        "$python" "$study/popularity.py" val ml-20m full 125 500 1000 2000 8000
        "$python" "$study/popularity.py" val yelp p01 32 64 128 256 512 1024 2048
        "$python" "$study/popularity.py" val beer p01 8 32 64 128 512 2048 8192
        for dataset in ml-20m yelp beer; do "$python" "$study/graph.py" val "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/nonnegative.py" val "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/long_walk.py" val "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/ridge_limit.py" val "$dataset"; done
        ;;
    test)
        for dataset in ml-20m yelp beer; do "$python" "$study/study.py" test "$dataset" full; done
        for fit in full cap8 matched; do "$python" "$study/study.py" test ml-1m "$fit" --densities full; done
        "$python" "$study/paths.py" test
        "$python" "$study/beer_utility.py" test
        "$python" "$study/donors.py"
        "$python" "$study/breakdown.py"
        "$python" "$study/popularity.py" test ml-20m full
        "$python" "$study/popularity.py" test yelp p01
        "$python" "$study/popularity.py" test beer p01
        for dataset in ml-20m yelp beer; do "$python" "$study/graph.py" test "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/nonnegative.py" test "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/long_walk.py" test "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/ridge_limit.py" test "$dataset"; done
        "$python" "$study/summarize.py"
        "$python" "$study/verify.py"
        ;;
    followup)
        "$python" "$study/repeated_thinning.py"
        "$python" "$study/transplant.py"
        "$python" "$study/additive.py" val yelp p01 32 64 128 256 512 1024 2048
        "$python" "$study/additive.py" val beer p01 8 32 64 128 512 2048 8192
        "$python" "$study/additive.py" val ml-20m full 125 500 1000 2000 8000
        "$python" "$study/additive.py" test ml-20m full
        "$python" "$study/additive.py" test yelp p01
        "$python" "$study/additive.py" test beer p01
        "$python" "$study/city.py" val
        "$python" "$study/city.py" test
        "$python" "$study/sign_reach.py"
        "$python" "$study/summarize.py" --followup
        ;;
    review)
        "$python" "$study/source_check.py"
        "$python" "$study/direct_challenger.py" val
        "$python" "$study/direct_challenger.py" test
        for dataset in yelp beer; do "$python" "$study/gated_magnitudes.py" val "$dataset"; done
        for dataset in yelp beer; do "$python" "$study/gated_magnitudes.py" test "$dataset"; done
        ;;
    external)
        for stage in prepare base walk gate-val gate-test outcome; do
            "$python" "$study/external.py" "$stage"
        done
        "$python" "$study/verify.py" --manifest
        ;;
    snapshot) "$python" "$study/snapshot.py" ;;
    paper)
        export SOURCE_DATE_EPOCH=1796860800 FORCE_SOURCE_DATE=1 TZ=UTC
        "$python" "$study/figure.py"
        (cd "$study" && pandoc report.md --pdf-engine=xelatex --standalone -V papersize=a4 \
            -V geometry:margin=21mm -V fontsize=11pt -V mainfont='TeX Gyre Pagella' \
            -V CJKmainfont='Noto Serif CJK SC' -V monofont='DejaVu Sans Mono' \
            -V colorlinks=true -V urlcolor=teal -V linestretch=1.12 -o report.pdf)
        ;;
    check) "$python" "$study/checks.py" ;;
    *) echo "Expected fetch, prepare, validate, controls, test, followup, review, external, snapshot, paper or check" >&2; exit 2 ;;
esac
