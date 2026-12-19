#!/usr/bin/env bash
# Run from the repository root. Data and request-level outputs stay under artifacts/.
set -euo pipefail
source_dir=agents/collaborative-memory/basket
work=artifacts/collaborative-memory/basket
mkdir -p "$work"
export UV_CACHE_DIR=/tmp/uv-basket OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

run_basket_step() {
    uv run --locked --offline python "$source_dir/$1"
}

if [[ ! -f "$work/retail2.zip" ]]; then
    curl --fail --location --retry 2 --silent --show-error \
        https://archive.ics.uci.edu/static/public/502/online+retail+ii.zip \
        --output "$work/retail2.zip"
fi
if [[ ! -f "$work/transactions.rds" ]]; then
    curl --fail --location --retry 2 --silent --show-error \
        https://raw.githubusercontent.com/bradleyboehmke/completejourney/master/data/transactions.rds \
        --output "$work/transactions.rds"
fi
run_basket_step check.py
run_basket_step retail.py
run_basket_step fit.py
run_basket_step evaluate.py
run_basket_step controls.py
run_basket_step summarize.py
run_basket_step trades.py
run_basket_step journey.py
run_basket_step grocery.py
run_basket_step witness.py
