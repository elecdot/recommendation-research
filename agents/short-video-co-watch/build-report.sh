#!/usr/bin/env bash
set -euo pipefail
export SOURCE_DATE_EPOCH=1796860800 FORCE_SOURCE_DATE=1 TZ=UTC
study_dir="$(cd "$(dirname "$0")" && pwd)"
cd "$study_dir"
pandoc report.md --pdf-engine=xelatex --from=markdown --standalone \
  -V papersize=a4 -V geometry:margin=20mm -V fontsize=11pt \
  -V mainfont='TeX Gyre Pagella' -V CJKmainfont='Noto Serif CJK SC' \
  -V monofont='DejaVu Sans Mono' -V colorlinks=true -V linkcolor=teal -V urlcolor=teal \
  -V linestretch=1.13 -o report.pdf
