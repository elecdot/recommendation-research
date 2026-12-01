#!/usr/bin/env bash
set -euo pipefail

study=agents/on-device-candidate-budget
repo="$(git rev-parse --show-toplevel)"
cd "$repo"
raw=artifacts/on-device-candidate-budget/raw
datasets=(yoochoose retailrocket globo)
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

fetch() {
  local name="$1" digest="$2" url="$3"
  mkdir -p "$raw"
  if [[ -f "$raw/$name" ]]; then
    echo "$digest  $raw/$name" | sha256sum --check
    return
  fi
  if ! curl --fail --location --retry 3 --continue-at - --output "$raw/$name.part" "$url"; then
    curl --fail --location --retry 3 --output "$raw/$name.restart" "$url"
    echo "$digest  $raw/$name.restart" | sha256sum --check
    mv "$raw/$name.restart" "$raw/$name.part"
  fi
  echo "$digest  $raw/$name.part" | sha256sum --check
  mv "$raw/$name.part" "$raw/$name"
}

python_study() {
  .venv/bin/python "$study/$1.py" "${@:2}"
}

data() {
  uv sync --locked
  fetch yoochoose-clicks.zip 0b7fe252a8fb9327d7063a43f0e993bcdaf130a81c52a188ccd19e99f9c9d839 https://zenodo.org/records/7412233/files/yoochoose-clicks.dat.zip
  fetch retailrocket.zip b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191 https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/events.csv
  fetch globo.zip 032d4727ab6c6d459f46e5a5ce6684c4fc392c9d47b348b1f04cd72d8affa245 https://www.kaggle.com/api/v1/datasets/download/gspmoreira/news-portal-user-interactions-by-globocom
  fetch retail-properties1.zip c30b04ecd7d38a6654e26ce94f06e8e38d19d18f0f3646056fe064c9b5e0f679 https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/item_properties_part1.csv
  fetch retail-properties2.zip 50ec1de95e3fa8fd906b917d3403c3cce2618fe828c0825eed8adfac91a67d1e https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/item_properties_part2.csv
  python_study prepare "${datasets[@]}"
  for dataset in "${datasets[@]}"; do python_study category_data "$dataset"; done
}

main_runs() {
  python_study checks
  for dataset in "${datasets[@]}"; do
    python_study snapshots "$dataset" confirm
    for mode in main side16 side64 two_clicks; do python_study frozen "$mode" "$dataset"; done
  done
  python_study analyze
}

supplement() {
  for dataset in "${datasets[@]}"; do
    python_study category_study confirm "$dataset"
    python_study reprice confirm "$dataset"
    python_study precision confirm "$dataset"
  done
  python_study category_study results
  python_study reprice results
  python_study precision results
  python_study hourly run
  python_study hourly results
  python_study matched
  python_study evidence
}

development() {
  for dataset in "${datasets[@]}"; do
    python_study snapshots "$dataset" dev
    for stage in servers layouts challengers pruning static; do python_study design "$stage" "$dataset"; done
  done
  python_study frozen freeze
  for dataset in "${datasets[@]}"; do
    python_study category_study dev "$dataset"
    python_study reprice tune "$dataset"
    python_study precision dev "$dataset"
  done
  python_study category_study freeze
  python_study reprice freeze
  python_study precision freeze
}

verify() {
  python_study checks
  python_study replicate
  python_study evidence
}

figure() {
  uv run --locked --with matplotlib==3.10.8 python "$study/figure.py"
}

case "${1:-all}" in
  data) data ;;
  develop) development ;;
  main) main_runs ;;
  supplement) supplement ;;
  verify) verify ;;
  figure) figure ;;
  paper) python_study paper ;;
  all) data; main_runs; supplement; verify; figure ;;
  *) echo "Use data, develop, main, supplement, verify, figure, paper or all." >&2; exit 2 ;;
esac
