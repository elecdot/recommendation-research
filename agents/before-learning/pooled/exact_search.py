"""Finite reservoir identification by exhaustive integer dynamic programming."""

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import pairwise, product
from math import comb, prod

# Each reservoir contains a fraction p of Bernoulli((1+z)/2) arms. Others are fair.
# Entries are integers (denominator of p, denominator of z). All p Delta^2 = 1/128.
WORLDS = ((2, 4), (8, 2), (32, 1))
D = 32
assert {Fraction(1, 4 * p * z**2) for p, z in WORLDS} == {Fraction(1, 128)}


@cache
def masses(arm, world):
    """Null-relative masses, scaled by D**depth, both total and marked."""
    h, t = arm
    q, d = world
    marked = (d + 1) ** h * (d - 1) ** t * (D // d) ** (h + t)
    total = (q - 1) * D ** (h + t) + marked
    assert total % q == marked % q == 0
    return total // q, marked // q


def pay(state, chosen, world):
    """Append the mark of the reported index (or a fresh name, chosen=-1)."""
    q, _ = world
    if chosen == -1:
        return (D // q) * prod(masses(arm, world)[0] for arm in state)
    return D * prod(masses(arm, world)[int(i == chosen)] for i, arm in enumerate(state))


def allocations(state, amount, j=0, top=0):
    """All batch allocations up to identical histories and fresh-arm permutations."""
    if j >= len(state) and amount == 0:
        yield ()
        return
    if j >= len(state):
        lo = 1
        hi = min(amount, top) if j > len(state) else amount
    else:
        lo = 0
        hi = min(amount, top) if j > 0 and state[j - 1] == state[j] else amount
    for take in range(lo, hi + 1):
        for rest in allocations(state, amount - take, j + 1, take):
            yield (take,) + rest


def steps(state, batch):
    initial = state + ((0, 0),) * (len(batch) - len(state))
    for counts in product(*(range(b + 1) for b in batch)):
        after = tuple(
            sorted(
                (arm[0] + w, arm[1] + b - w)
                for w, b, arm in zip(counts, batch, initial, strict=True)
            )
        )
        yield after, prod(comb(b, w) for b, w in zip(batch, counts, strict=True))


def solve(budget, rounds):
    """Independent best objective for each known world and the equal mixture."""
    partitions = (1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42, 56, 77, 101, 135)
    assert len(set(allocations((), budget))) == partitions[budget]

    @cache
    def opt(state, remaining, r):
        if remaining == 0:
            value = [[pay(state, k, w) for w in WORLDS] for k in range(-1, len(state))]
            return tuple(map(max, zip(*value, strict=True))) + (max(map(sum, value)),)
        # One pull suffices as the next batch when full adaptation is available.
        sizes = (
            (1,)
            if r >= remaining
            else (remaining,)
            if r == 1
            else range(1, remaining + 1)
        )
        best = (0,) * (len(WORLDS) + 1)
        for size in sizes:
            for batch in allocations(state, size):
                val = [0] * len(best)
                for successor, mult in steps(state, batch):
                    for i, z in enumerate(opt(successor, remaining - size, r - 1)):
                        val[i] += mult * z
                best = tuple(map(max, zip(best, val, strict=True)))
        return best

    answer = opt((), budget, rounds)
    denominator = D ** (budget + 1) * 2**budget
    for w in WORLDS:
        # Direct single-batch normalization under each true law.
        for batch in allocations((), budget):
            total = sum(
                prod(masses(a, w)[0] for a in state) * mult
                for state, mult in steps((), batch)
            )
            assert total * D == denominator
    individual = [Fraction(v, denominator) for v in answer[:-1]]
    oracle = sum(individual) / len(WORLDS)
    common = Fraction(answer[-1], denominator * len(WORLDS))
    assert 0 < common <= oracle <= 1
    if budget == 1:
        # A head says keep this item. After a tail choose a new name.
        assert individual == [
            Fraction(1, q) + Fraction(q - 1, 2 * d * q**2) for q, d in WORLDS
        ]
        assert common == oracle
    info = {
        "budget": budget,
        "rounds": rounds,
        "states": opt.cache_info().currsize,
        "known_success": [str(p) for p in individual],
        "mean_known": str(oracle),
        "best_common_success": str(common),
        "regret_lower_bound": str(oracle - common),
    }
    opt.cache_clear()
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", type=int, default=9)
    args = parser.parse_args()
    if not 1 <= args.budget <= 14:
        parser.error("this exhaustive check supports budgets 1 through 14")
    rows = [
        solve(args.budget, r) for r in sorted({1, min(2, args.budget), args.budget})
    ]
    for a, b in pairwise(rows):
        for key in ("mean_known", "best_common_success"):
            assert Fraction(a[key]) <= Fraction(b[key])
    print(json.dumps({"reservoir_parameters": WORLDS, "comparisons": rows}, indent=2))


if __name__ == "__main__":
    main()
