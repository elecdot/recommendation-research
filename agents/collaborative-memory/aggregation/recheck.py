"""Independent checks of the two Jester comparisons and their decomposition.

Uses iterative proportional fitting of 45 two-way margins, not the
gradient optimization, profile-index lookup or score table in gauge.py.
The rating reader and exclusions are shared. Prints only aggregate errors.
"""

import csv
from itertools import combinations, product
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3] / "artifacts/collaborative-memory/aggregation"
PAIRS = list(combinations(range(10), 2))
STATES = np.array(list(product((0, 1), repeat=10)), dtype=np.int32)


def load(k):
    return (np.load(ROOT / f"jester-{k}.npy") > 0).astype(np.int32)


def ipf(x):
    patterns = [STATES[:, i]*2 + STATES[:, j] for i, j in PAIRS]
    target = [np.bincount(2*x[:, i]+x[:, j], minlength=4)/len(x) for i, j in PAIRS]
    prob = np.ones(len(STATES)) / len(STATES)
    for _ in range(500):
        errors = []
        for keys, expected in zip(patterns, target, strict=True):
            current = np.bincount(keys, weights=prob, minlength=4)
            prob *= (expected / current)[keys]
            errors.append(np.abs(current-expected).max())
        if max(errors) < 1e-12:
            return prob
    raise AssertionError("IPF failed to converge")


def winners(x, weight=None):
    policy = np.empty((len(PAIRS), 4), dtype=int)
    for j, (a, b) in enumerate(PAIRS):
        status = 2*x[:, a]+x[:, b]
        for answer in range(4):
            subset = status == answer
            if weight is None:
                hits = x[subset].sum(axis=0)
            else:
                hits = (weight[subset, None]*x[subset]).sum(axis=0)
            hits[[a, b]] = -1
            policy[j, answer] = hits.round(12).argmax()
    return policy


def utility(x, policy):
    result = np.zeros(len(x))
    for j, (a, b) in enumerate(PAIRS):
        decision = policy[j, 2*x[:, a]+x[:, b]]
        result += x[np.arange(len(x)), decision]
    return result/len(PAIRS)


def run():
    train = load(1)
    train = train[np.random.default_rng(20261201).permutation(len(train))[:16384]]
    simple = winners(STATES, ipf(train))
    full = winners(train)
    assert np.sum(simple != full) == 8
    for volume in (2, 3):
        y = load(volume)
        truth = winners(y)
        rich, small, best = [utility(y, policy) for policy in (full, simple, truth)]
        diff = rich - small
        with Path(f"panel_results/confirm-{volume}-choices.csv").open() as f:
            record = next(r for r in csv.DictReader(f) if r["t"] == "2" and r["policy"] == "raw")
        np.testing.assert_allclose(
            [rich.mean(), diff.mean(), diff.std(ddof=1)/np.sqrt(len(y)), best.mean()],
            [float(record[name]) for name in ("rate", "excess", "paired_se", "oracle")],
            atol=1e-11,
            rtol=0,
        )
        with Path("panel_results/attribution.csv").open() as f:
            report = next(r for r in csv.DictReader(f) if r["cohort"] == f"vol{volume}")
        delta = utility(STATES, full)-utility(STATES, simple)
        projected = ipf(y) @ delta
        assert abs(projected - float(report["projected"])) < 1e-8
        print(f"volume {volume}: verified two-answer choices, moments and projection")


if __name__ == "__main__":
    run()
