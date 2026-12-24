"""Exploratory outputs on the largest Mixmosa component only."""

from collections import defaultdict

import numpy as np

from cards import load_development
from design import feature_cycle, oriented_pair, payoffs, plans, problem, rates


def main():
    observed = defaultdict(list)
    predicted = defaultdict(list)
    issues = []
    for event in load_development():
        for u, row in event.items():
            if len(row) < 2:
                continue
            features, ids = problem(event, u)
            a, r = rates(features)
            x, z = np.array([row[i] for i in ids]).T
            policies = plans(features)
            for name, k in [("cycle", None), ("best3", 3)]:
                cycle = feature_cycle(features, k)
                policies[name + "_opt"], policies[name] = oriented_pair(features, cycle)
            for name, p in policies.items():
                observed[name].append(payoffs(p, x, z))
                predicted[name].append(payoffs(p, a, r))
            issues.append(sum(f.asked for f in features))
    print("participant_events", len(issues), "mean_peer_dyads", np.mean(issues))
    for name in observed:
        print(
            name,
            "mean [any mutual, second mutual, reverse checks, any yes]",
            np.round(np.mean(observed[name], axis=0), 6),
        )
    for pair in ("random", "interest", "product", "cycle", "best3"):
        delta = np.array(observed[pair + "_opt"]) - np.array(observed[pair])
        ex = np.array(predicted[pair + "_opt"]) - np.array(predicted[pair])
        np.testing.assert_allclose(delta[:, 0], delta[:, 1], rtol=0, atol=1e-10)
        assert np.max(np.abs(delta[:, 2:])) <= 1e-9
        print(
            pair,
            "predicted and observed change",
            ex[:, 0].mean(),
            delta[:, 0].mean(),
            "strict plus and minus",
            (delta[:, 0] > 1e-9).sum(),
            (delta[:, 0] < -1e-9).sum(),
        )


if __name__ == "__main__":
    main()
