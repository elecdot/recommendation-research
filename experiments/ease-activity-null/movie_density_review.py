"""Recompute reported movie intervals and the four calibrated endpoint policies from frozen user events."""

import csv
import json
import math
import platform
from hashlib import file_digest
from pathlib import Path

import numpy as np
import scipy
from scipy import sparse
from scipy.stats import t

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "results/movie-density"
CACHE = ROOT / "artifacts/ease-activity-null/movie-density"
KS = (20, 100, 500)


def load(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def paired(off, on):
    n = len(off)
    delta = on - off
    mean = math.fsum(delta) / n
    se = math.sqrt(math.fsum((delta - mean) ** 2) / (n * (n - 1)))
    width = float(t.ppf(0.975, n - 1)) * se
    return [math.fsum(off) / n, math.fsum(on) / n, mean, mean - width, mean + width]


def main():
    sealed = json.loads((OUT / "assessment.json").read_bytes())
    assert digest(OUT / "frozen.json") == sealed["frozen_sha256"]
    assert digest(OUT / "reserve-split.json") == sealed["reserve_split_sha256"]
    assert digest(CACHE / "reserve-events.npz") == sealed["events_sha256"]
    rows = load(OUT / "reserve-results.csv")
    contrasts = load(OUT / "endpoint-contrasts.csv")
    keys = ("off", "on", "diff", "lo", "hi")
    max_error = max_identity = 0.0
    checked, crossed = 0, []
    with np.load(CACHE / "reserve-events.npz") as events:
        for row in rows:
            contrast = row["contrast"]
            if contrast in (
                "p0_full_minus_degree",
                "finite_ray_limit_full_minus_degree",
            ):
                contrast = contrast.removesuffix("_full_minus_degree")
            arr = events[row["level"] + "_" + contrast]
            assert arr.shape[0:2] == (2, 7884) and (
                arr.shape[2] != 1 or row["cutoff"] == "100"
            )
            j = KS.index(int(row["cutoff"])) if arr.shape[2] == 3 else 0
            calculated = paired(*arr[:, :, j])
            max_error = max(
                max_error,
                *(
                    abs(a - float(row[k]))
                    for a, k in zip(calculated, keys, strict=True)
                ),
            )
            checked += 1
        for row in contrasts:
            label = row["contrast"]
            prefix = next(
                (
                    p
                    for p in (
                        "fixed175_",
                        "direct_native_beta_",
                        "tail256_",
                        "tail512_",
                    )
                    if label.startswith(p)
                ),
                "",
            )
            suffix = label.removeprefix(prefix)
            source = (
                (
                    {"tail256": "native_tail_256", "tail512": "native_tail_512"}.get(
                        prefix[:-1], prefix[:-1]
                    )
                )
                if prefix
                else "native_selected"
            )
            j = KS.index(int(row["cutoff"]))
            lo, ly = events["yelp_" + source][:, :, j]
            hi, hy = events["movie_" + source][:, :, j]
            g_lo, g_hi = ly - lo, hy - hi
            max_identity = max(
                max_identity,
                float(np.max(abs((g_lo - g_hi) - ((ly - hy) - (lo - hi))))),
            )
            off, on = {
                "low_gain_minus_high_gain": (g_hi, g_lo),
                "on_low_minus_high": (hy, ly),
                "off_low_minus_high": (hi, lo),
            }[suffix]
            max_error = max(
                max_error,
                *(
                    abs(a - float(row[k]))
                    for a, k in zip(paired(off, on), keys, strict=True)
                ),
            )
            checked += 1
        for donor in ("yelp", "movie"):
            low = events["yelp_native_calibration_from_" + donor]
            high = events["movie_native_calibration_from_" + donor]
            for j, k in enumerate(KS):
                lo, ly = low[:, :, j]
                hi, hy = high[:, :, j]
                _, _, diff, lower, upper = paired(hy - hi, ly - lo)
                crossed.append(
                    {
                        "calibration_from": donor,
                        "k": k,
                        "low_off": lo.mean(),
                        "low_on": ly.mean(),
                        "high_off": hi.mean(),
                        "high_on": hy.mean(),
                        "low_minus_high_gain": diff,
                        "lo": lower,
                        "hi": upper,
                    }
                )
    assert max_error <= 1e-12 and max_identity <= 2e-16
    with (OUT / "shared-calibration.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(crossed[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(crossed)
    train = sparse.load_npz(CACHE.parent / "movie-32m/train.npz")
    h = sparse.load_npz(CACHE / "reserve/history.npz")
    y = sparse.load_npz(CACHE / "reserve/targets.npz")
    cold = train.getnnz(axis=0) == 0
    assert h.multiply(y).nnz == 0 and h.shape == y.shape == (7884, 20108)
    assert (
        sealed["cold_targets"] == y[:, cold].nnz
        and sealed["cold_histories"] == h[:, cold].nnz
    )
    review = {
        "screen_code_and_decision_commit": "4cf363f",
        "screen_freeze_commit": "081061a",
        "evidence_commit_prior_stage": "ea921bb",
        "score_code_and_data": "frozen.json",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "uv_lock_sha256": digest(ROOT / "uv.lock"),
        "events_sha256": sealed["events_sha256"],
        "validation_script_sha256": digest(Path(__file__)),
        "reserve_users": h.shape[0],
        "users_with_one_or_more_cold_targets": int(
            np.count_nonzero(y[:, cold].getnnz(axis=1))
        ),
        "per_level_rows": len(rows),
        "endpoint_rows": len(contrasts),
        "paired_rows_checked": checked,
        "max_summary_absolute_error": max_error,
        "max_user_interaction_identity_error": max_identity,
        "stable_sort_sample": "assessment.json",
        "commands_from_root": [
            "OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMEXPR_NUM_THREADS=1 uv run --locked python -u experiments/ease-activity-null/movie_density_fit.py",
            "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 uv run --locked python -u experiments/ease-activity-null/movie_density_reserve.py prepare",
            "OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMEXPR_NUM_THREADS=1 uv run --locked python -u experiments/ease-activity-null/movie_density_reserve.py assess",
            "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked python experiments/ease-activity-null/movie_density_figure.py",
            "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked python experiments/ease-activity-null/movie_density_review.py",
        ],
    }
    (OUT / "verification.json").write_text(
        json.dumps(review, indent=2, allow_nan=False) + "\n"
    )
    print(f"Verified {checked} paired rows; largest absolute error {max_error:.3g}.")


if __name__ == "__main__":
    main()
