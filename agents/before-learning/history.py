"""Check whether the recorded uniform marginal extends to a richer history."""

import csv
from datetime import datetime
from hashlib import file_digest
from itertools import pairwise
from pathlib import Path

import numpy as np

SOURCE = Path("artifacts/before-learning/men.csv")
DIGEST = "c4b6f65e62bf2c683914703ab6b875cc3e1b4ef0403a5779f548f5578cc34d6d"
K = 34


def first_slot():
    with SOURCE.open("rb") as stream:
        assert file_digest(stream, "sha256").hexdigest() == DIGEST
    items, times = [], []
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        for index, row in enumerate(csv.DictReader(stream)):
            if row["position"] != "1":
                continue
            assert float(row["propensity_score"]) == 1 / K
            items.append(int(row["item_id"]))
            times.append(datetime.fromisoformat(row["timestamp"]))
    assert index + 1 == 452949
    assert set(items) == set(range(K))
    assert all(a <= b for a, b in pairwise(times))
    micros = [(t - times[0]) // datetime.resolution for t in times]
    return np.array(items), np.array(micros)


def report(label, action, guess):
    assert action.shape == guess.shape and len(action)
    hit = np.count_nonzero(action == guess)
    low, past_low = action < K // 2, guess < K // 2
    repeat = action == guess
    # Outcome = 1 for a low ID, 0 otherwise. The probability of a low ID
    # is always 1/3 under A and 2/3 under B. The lighter half puts its
    # mass on the guess if possible, otherwise it samples uniformly.
    # Weights below are three times the target-to-recorded probability ratio.
    rare = np.where(low == past_low, K * repeat, 2)
    a = np.where(low, rare, 4)
    b = np.where(low, 4, rare)
    print(
        f"{label}: hits={hit}/{len(action)} rate={hit / len(action):.6f} "
        f"IPS_one={K * hit / len(action):.6f} "
        f"SNIPS_A={a[low].sum() / a.sum():.6f} SNIPS_B={b[low].sum() / b.sum():.6f}"
    )


def main():
    items, times = first_slot()
    print(f"position_1={len(items)} tied_times={np.sum(np.diff(times) == 0)}")
    counts = np.bincount(items)
    print(f"min_count={counts.min()} max_count={counts.max()}")
    # Exact expectation for adjacent matches in a uniform random permutation.
    n = len(items)
    shuffled = (counts @ (counts - 1)) / (n * (n - 1))
    print(f"uniform={1 / K:.6f} random_permutation={shuffled:.6f}")
    report("previous", items[1:], items[:-1])
    # A fixed delay excludes any information from near-simultaneous entries.
    for seconds in (1, 10, 60, 600, 3600):
        before = np.searchsorted(times, times - seconds * 10**6, side="right") - 1
        keep = before >= 0
        report(f"delay_{seconds}s", items[keep], items[before[keep]])


if __name__ == "__main__":
    main()
