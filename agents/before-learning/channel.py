"""A finite resampling check. No causal interpretation of successive views."""

import csv
from hashlib import file_digest
from pathlib import Path

import numpy as np

ROOT = Path("artifacts/short-video-co-watch/KuaiRand-Pure/data")
LOG = "log_random_4_22_to_5_08_pure.csv"
ITEMS = "video_features_basic_pure.csv"
DIGESTS = {
    LOG: "60b80994da969cd53da4d50c37ba3dafd6fb185df804c92c8410df34845a9d2c",
    ITEMS: "a6f7ee02684c5777422306cdc416e170302288aa89aca9dfea995edbd625bcc2",
}


def rows(name):
    with (ROOT / name).open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == DIGESTS[name]
    with (ROOT / name).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def panel():
    lengths = {int(row["video_id"]): float(row["video_duration"] or 0)
               for row in rows(ITEMS)}
    # Only two of the earlier study's ten viewer folds for development.
    fold = np.random.default_rng(20261210).permutation(27285) % 10
    counts = np.zeros((len(fold), 3, 4), dtype=int)
    for row in rows(LOG):
        u = int(row["user_id"])
        if fold[u] >= 2 or row["tab"] != "1":
            continue
        assert row["is_rand"] == "1"
        d = lengths[int(row["video_id"])]
        p = int(row["play_time_ms"])
        if not 6000 <= d < 30000 or p < 0:
            continue
        group = int(d >= 12000) + int(d >= 18000)
        counts[u, group] += [1, p >= 2000, p >= 5000, p >= min(d, 18000)]
    return counts[(counts[:, :, 0] > 0).all(axis=1)]


def compare(x, y):
    # Rows are viewers. Columns follow the three groups in increasing length.
    next_y = np.roll(y, -1, axis=1)
    prev_y = np.roll(y, 1, axis=1)
    forward = (x * next_y + (1 - x) * prev_y).mean(axis=1)
    backward = (x * prev_y + (1 - x) * next_y).mean(axis=1)
    area = ((x[:, 0] - x[:, 2]) * (y[:, 1] - y[:, 2])
            - (x[:, 1] - x[:, 2]) * (y[:, 0] - y[:, 2]))
    delta = forward - backward
    np.testing.assert_allclose(delta, 2 * area / 3, atol=1e-14, rtol=0)
    return forward.mean(), backward.mean(), delta.mean()


def main():
    counts = panel()
    print(f"eligible={len(counts)} grouped_events={counts[:, :, 0].sum(axis=0)}")
    rates = counts[:, :, 1:] / counts[:, :, :1]
    x = rates[:, :, 0]
    for i, name in enumerate(("two_seconds", "five_seconds", "moving_cutoff")):
        plus, minus, gap = compare(x, rates[:, :, i])
        print(f"{name}: forward={plus:.8f} backward={minus:.8f} gap={gap:.8f}")


if __name__ == "__main__":
    main()
