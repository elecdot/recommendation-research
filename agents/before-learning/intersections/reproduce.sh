#!/usr/bin/env bash
# Reproduce aggregate certificates. Run from the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=agents/before-learning/intersections

run_proof() {
    uv run --locked --offline python -B -W error "$@"
}

case "$#" in
    0) mode=synthetic ;;
    1) mode=$1 ;;
    *) printf 'Usage: bash %s [synthetic|survey|all]\n' "$0" >&2; exit 2 ;;
esac
case "$mode" in
    synthetic|survey|all) ;;
    *) printf 'Unknown check set: %s\n' "$mode" >&2; exit 2 ;;
esac

if [[ "$mode" != survey ]]; then
    run_proof "$d/verify.py" | cmp "$d/verify.json" -
    sed -n '/^from itertools import product$/,/^PY$/p' "$d/referee-grams.md" |
        sed '$d' | run_proof -
    sed -n '/^import re$/,/^PY$/p' "$d/referee-final.md" |
        sed '$d' | run_proof -
    printf 'Synthetic checks passed.\n'
fi

if [[ "$mode" != synthetic ]]; then
    run_proof "$d/survey_projection.py" | cmp "$d/survey.json" -
    run_proof "$d/survey_minimum.py" | cmp "$d/minimum.json" -
    run_proof "$d/survey_game.py" | cmp "$d/game.json" -
    sed -n '/^from hashlib import sha256$/,/^PY$/p' "$d/referee-survey.md" |
        sed '$d' | run_proof -
    printf 'Survey certificates and independent checks passed.\n'
fi
