"""Post hoc competitors that acquire only eight new marginal frequencies.

The target data contribute no pair counts to the two new forecasts or to the
tilted choice rule. The pair-based results are separate comparison points.
"""
import numpy as np

from jester import cells, fit, pair_rule, reward, summary
from jester_inputs import ratings


def independent(states, means):
    return np.where(states == 1, means, 1-means).prod(axis=1)


def tilt(states, starting, means):
    # Sequentially rescale the two slices of each coordinate to the target margin.
    p = starting.copy()
    for _ in range(1000):
        for x, target in zip(states.T, means, strict=True):
            current = p @ x
            assert 0 < current < 1
            p *= np.where(x == 1, target/current, (1-target)/(1-current))
        if np.max(np.abs(p @ states - means)) < 1e-12:
            return p
    raise ArithmeticError("Marginal constraints not satisfied")


def run():
    old, _, valid = ratings(1)
    x = (old[valid, 1:-1] > 0).astype(int)
    perm = np.random.default_rng(20261201).permutation(len(x))
    source, pilot = x[perm[:16384]], x[perm[16384:]]
    states, prior = fit(source)
    pair = pair_rule(source, 2)
    rich = cells(source, 2)[0].argmax(axis=2)
    _, choices, _, codes = cells(states, 2)

    def values(policy):
        return reward(states, policy, choices, codes).mean(axis=0)

    baseline = values(pair)
    delta = values(rich) - baseline
    powers = 1 << np.arange(8)
    estimate = delta[pilot @ powers].mean()
    correction = estimate - independent(states, pilot.mean(axis=0)) @ delta
    print("training and pilot positive rates", source.mean(axis=0), pilot.mean(axis=0))
    for tag in (3, 4):
        raw, _, keep = ratings(tag, later=True)
        target = (raw[keep, 1:-1] > 0).astype(int)
        results = []
        for r in range(64 if tag == 3 else 1):
            seed = [81319, tag, r] if r else [81319, tag]
            order = np.random.default_rng(seed).permutation(len(target))
            first, last = np.array_split(order, 2)
            early = target[first]
            means = early.mean(axis=0)
            product = independent(states, means)
            updated = tilt(states, prior, means)
            forecast = [estimate, product @ delta + correction, updated @ delta]
            policy = cells(states, 2, updated)[0].round(12).argmax(axis=2)
            # The benchmark below additionally acquires the new pair counts.
            _, projected = fit(early)
            forecast.append(projected @ delta)
            refit = cells(states, 2, projected)[0].round(12).argmax(axis=2)
            held_out = target[last] @ powers
            actual = delta[held_out].mean()
            results.append([actual, *forecast])
            if r == 0:
                diff = (values(refit) - values(policy))[held_out]
                print(tag, "early rates", means)
                print("actual, old, independent + offset, tilt, new pair projection per 1000",
                      1000*np.array(results[0]))
                print("tilted choice gain over old pair per 1000",
                      1000*(values(policy) - baseline)[held_out].mean())
                print("refitted pair minus tilt and SE per 1000", 1000*np.array(summary(diff[None, :])))
        if tag == 3:
            y = np.array(results)*1000
            print("64 reused splits, negative counts", (y < 0).sum(axis=0))
            print("means", y.mean(axis=0), "mean absolute errors", np.abs(y[:, 1:]-y[:, :1]).mean(0))


if __name__ == "__main__":
    run()
