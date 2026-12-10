#!/usr/bin/env bash
set -euo pipefail
study_dir="$(cd "$(dirname "$0")" && pwd)"
repo_dir="$(cd "$study_dir/../.." && pwd)"
cd "$repo_dir"
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
export COWATCH_ARTIFACTS="${COWATCH_ARTIFACTS:-$repo_dir/artifacts/short-video-co-watch}"
case "${1:-}" in
  prepare)
    mkdir -p "$COWATCH_ARTIFACTS"
    archive="$COWATCH_ARTIFACTS/KuaiRand-Pure.tar.gz"
    expected=c814bf6f3624c0cfae83c57de3df26b2ed206e5c57bab4c4dcbfabbabe20cbf0
    if [[ ! -f "$archive" ]]; then
      curl --fail --location --retry 2 https://zenodo.org/records/10439422/files/KuaiRand-Pure.tar.gz --output "$archive.part"
      printf '%s  %s\n' "$expected" "$archive.part" | sha256sum --check
      mv "$archive.part" "$archive"
    fi
    printf '%s  %s\n' "$expected" "$archive" | sha256sum --check
    tar -xzf "$archive" -C "$COWATCH_ARTIFACTS" --no-same-owner --no-same-permissions \
      KuaiRand-Pure/data/video_features_basic_pure.csv \
      KuaiRand-Pure/data/log_standard_4_08_to_4_21_pure.csv \
      KuaiRand-Pure/data/log_standard_4_22_to_5_08_pure.csv \
      KuaiRand-Pure/data/log_random_4_22_to_5_08_pure.csv
    ;;
  develop|test)
    for script in ranking_study disagreement paired_results allocation; do
      uv run --locked python "$study_dir/$script.py" "$1"
    done
    ;;
  followup)
    uv run --locked python "$study_dir/audience_check.py" freeze
    uv run --locked python "$study_dir/audience_check.py" test
    uv run --locked python "$study_dir/transfer_audit.py"
    uv run --locked python "$study_dir/randomization_audit.py"
    uv run --locked python "$study_dir/normalization_check.py"
    uv run --locked python "$study_dir/calibration_source.py"
    uv run --locked python "$study_dir/checks.py"
    ;;
  dense)
    dense_dir="$COWATCH_ARTIFACTS/dense"
    mkdir -p "$dense_dir"
    archive="$dense_dir/KuaiRec.zip"
    expected=c23f211cf109c7a060a25a4afe9e8c681b1ccbbc816cca921d87ad37dd11c70c
    if [[ ! -f "$archive" ]]; then
      curl --fail --location --retry 2 https://zenodo.org/records/18164998/files/KuaiRec.zip --output "$archive.part"
      printf '%s  %s\n' "$expected" "$archive.part" | sha256sum --check
      mv "$archive.part" "$archive"
    fi
    printf '%s  %s\n' "$expected" "$archive" | sha256sum --check
    for phase in prepare develop precision evaluate crossed; do
      uv run --locked python "$study_dir/dense_panel.py" "$phase" --work "$dense_dir"
    done
    for script in dense_cold dense_types; do
      for phase in develop evaluate; do
        uv run --locked python "$study_dir/$script.py" "$phase" --work "$dense_dir"
      done
    done
    ;;
  all)
    for phase in prepare develop test followup dense; do
      bash "$study_dir/reproduce.sh" "$phase"
    done
    ;;
  paper)
    uv run --locked python "$study_dir/figure.py"
    bash "$study_dir/build-report.sh"
    ;;
  *)
    echo 'Usage: bash agents/short-video-co-watch/reproduce.sh {all|prepare|develop|test|followup|dense|paper}' >&2
    exit 2
    ;;
esac
