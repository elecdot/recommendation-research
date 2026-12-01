#!/usr/bin/env bash
set -euo pipefail
repo="$(git rev-parse --show-toplevel)"
cd "$repo"
sv=agents/successor-row-value
old=artifacts/on-device-candidate-budget/raw
stage=artifacts/successor-row-value/raw
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p artifacts/successor-row-value
# Stages reuse large snapshot and packet files in this checkout.
exec 9>artifacts/successor-row-value/reproduce.lock
flock 9

fetch() {
  local file="$1" expected="$2" url="$3"
  if [[ -f "$file" ]]; then
    echo "$expected  $file" | sha256sum --check
    return
  fi
  if ! curl --fail --location --retry 3 --retry-all-errors --continue-at - --output "$file.part" "$url"; then
    curl --fail --location --retry 3 --output "$file.restart" "$url"
    echo "$expected  $file.restart" | sha256sum --check
    mv "$file.restart" "$file.part"
  fi
  echo "$expected  $file.part" | sha256sum --check
  mv "$file.part" "$file"
}

data() {
  uv sync --locked
  mkdir -p "$old" "$stage"
  fetch "$old/yoochoose-clicks.zip" 0b7fe252a8fb9327d7063a43f0e993bcdaf130a81c52a188ccd19e99f9c9d839 https://zenodo.org/records/7412233/files/yoochoose-clicks.dat.zip
  fetch "$old/retailrocket.zip" b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191 https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/events.csv
  fetch "$old/globo.zip" 032d4727ab6c6d459f46e5a5ce6684c4fc392c9d47b348b1f04cd72d8affa245 https://www.kaggle.com/api/v1/datasets/download/gspmoreira/news-portal-user-interactions-by-globocom
  fetch "$stage/otto-train.zip" ae11a23676ba29eeeb6e1348b81e353c530da3bc059353cad67247e9616acb2f https://www.kaggle.com/api/v1/datasets/download/otto/recsys-dataset/otto-recsys-train.jsonl
  fetch "$stage/otto-test.zip" a8ffe611cbfa3d761e23b445cfa78c565ad03d1e9bdba5e363537ea4a637dbf5 https://www.kaggle.com/api/v1/datasets/download/otto/recsys-dataset/otto-recsys-test.jsonl
  fetch "$stage/adressa.tar.gz" a68a1af8322e7fabada7a8b8a118ba0564beab7eb0433e80b3dec13cf5158e03 https://reclab.idi.ntnu.no/dataset/one_week.tar.gz
}

run() { .venv/bin/python "$sv/pipeline.py" "$@"; }
histories() { for d in otto adressa; do run history "$d" "$@"; done; }
confirm() { for d in otto adressa; do run confirm "$d"; done; }
extra() { for d in otto adressa; do run supplement "$d" "$@"; done; }
figure() { uv run --locked --with matplotlib==3.10.8 python "$sv/figure.py"; }

case "${1:-all}" in
  data) data ;;
  discovery) run discovery ;;
  history) histories "${@:2}" ;;
  select) for d in otto adressa; do run select "$d"; done ;;
  confirmation) confirm ;;
  supplement) extra "${@:2}" ;;
  checks) run checks ;;
  figure) figure ;;
  paper) .venv/bin/python agents/on-device-candidate-budget/paper.py --input "$sv/report.md" --subtitle "在双重质量约束下预测协同关系的传输价值" --date "2026 年 12 月 2 日" --running-title "同步前的关系选择" --epoch 1796169600 ;;
  all) data; run discovery; histories; run checks; confirm; extra; .venv/bin/python "$sv/evidence.py"; figure ;;
  *) echo "Choose all, data, discovery, history, select, confirmation, supplement, checks, figure or paper." >&2; exit 2 ;;
esac
