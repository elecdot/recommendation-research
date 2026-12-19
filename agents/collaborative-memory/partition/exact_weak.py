"""Follow-up allowing any best action, for the same releases as exact_map.py."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np

from exact_map import (
    B, compact, feasible_losses, local_choices, masks, permutation, score_gaps,
    scores_and_weights, summarize, write,
)


def bits(mask):
    while mask:
        yield mask & -mask
        mask &= mask - 1


def strict_sets(start, opts):
    """Find the inclusion-maximal feasible partial strict sign requirements.

    Each pair (mask, positives) requires the selected coordinates of
    the gap vector to have exactly the indicated strict signs. Others
    are free. Compute full strict assignments first, then test only
    partial assignments that cannot inherit feasibility from them.
    """
    full = (1 << len(start)) - 1
    if not full:
        return {(0, 0)}
    place = 1 << np.arange(len(start))

    def feasible(mask, positives):
        signs = ((place & mask) > 0) * np.where((place & positives) > 0, 1, -1)
        values = opts * signs
        best = values.max(axis=1)
        cap = start * signs + best.sum(axis=0) - np.abs(signs)
        return feasible_losses(best[:, None] - values, cap)

    strict = {y for y in range(full + 1) if feasible(full, y)}
    # Every restriction of a feasible strict assignment is feasible.
    # Any infeasible restriction rules out its extensions.
    valid = {0: {0}}
    maximal = {(0, 0)}
    for mask in range(1, full + 1):
        inherited = {y & mask for y in strict}
        viable = inherited.copy()
        if mask != full:
            first = mask & -mask
            smaller = [mask ^ bit for bit in bits(mask ^ first)]
            for sub in valid[mask ^ first]:
                for y in (sub, sub | first):
                    if y in inherited:
                        continue
                    if all((y & s) in valid[s] for s in smaller) and feasible(mask, y):
                        viable.add(y)
        valid[mask] = viable
        for y in viable:
            maximal.add((mask, y))
            for bit in bits(mask):
                sub = mask ^ bit
                maximal.discard((sub, y & sub))
    return maximal


def cover(dimension, maximal):
    """Minimum number of full answer vectors extending every maximal pattern."""
    full = (1 << dimension) - 1
    strict = sum(mask == full for mask, _ in maximal)
    partial = sorted((mask, y) for mask, y in maximal if mask != full)
    if not partial:
        return strict
    covers = set()
    for answer in range(full + 1):
        covered = sum(1 << i for i, (mask, y) in enumerate(partial) if answer & mask == y)
        if covered:
            covers.add(covered)
    by_bit = {1 << i: [c for c in covers if c & (1 << i)] for i in range(len(partial))}

    @lru_cache(None)
    def solve(left):
        if not left:
            return 0
        selected = min(bits(left), key=lambda bit: len(by_bit[bit]))
        return 1 + min(solve(left & ~c) for c in by_bit[selected])

    return strict + solve((1 << len(partial)) - 1)


def optimum(grams, sizes):
    origin, changes, _ = local_choices(grams, sizes)
    scores, _ = scores_and_weights(grams.sum(axis=0), sizes.sum(), origin)
    gaps = score_gaps(scores, changes)
    opt, _, possible = masks(gaps)
    # Where the same action is optimal in every file, take it for free.
    # Else at most two actions can win even when ties are unrestricted.
    free = opt.any(axis=-1)
    contenders = (gaps.swapaxes(-1, -2) <= 0).all(axis=-1)
    assert (contenders[~free].sum(axis=-1) == 2).all()
    assert np.array_equal(contenders[~free], possible[~free])
    start, opts = compact(scores, changes, possible)
    selected = ~free[possible.sum(axis=-1) == 2]
    start, opts = start[selected], opts[:, :, selected]
    full = (1 << len(start)) - 1
    maximal = strict_sets(start, opts)
    count = cover(len(start), maximal)
    return dict(unresolved_cells=len(start),
                strict_patterns=sum(mask == full for mask, _ in maximal),
                maximal_patterns=len(maximal), messages=count, bits=(count - 1).bit_length())


def check_small():
    # Direct Cartesian products and every subset of the binary answer
    # alphabet give small independent ground truths for both steps.
    rand = np.random.default_rng(68254)
    for _ in range(250):
        dim, groups, width = (int(rand.integers(1, v)) for v in (4, 5, 4))
        opts = rand.integers(-2, 3, size=(groups, width, dim))
        start = rand.integers(-3, 4, size=dim)
        patterns = set()
        for index in product(range(width), repeat=groups):
            gap = start + opts[np.arange(groups), index].sum(axis=0)
            fixed = sum(1 << i for i, z in enumerate(gap) if z != 0)
            positive = sum(1 << i for i, z in enumerate(gap) if z > 0)
            patterns.add((fixed, positive))
        maximal = {(m, y) for m, y in patterns
                   if not any(m != n and m & n == m and z & m == y for n, z in patterns)}
        assert maximal == strict_sets(start, opts)
        candidates = range(1 << dim)
        size = next(k for k in range(1, 1 + len(candidates))
                    if any(all(any(a & m == y for a in subset) for m, y in patterns)
                           for subset in combinations(candidates, k)))
        assert size == cover(dim, maximal)


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = cli.parse_args()
    check_small()
    rows = []
    for rep in range(32):
        for volume in (2, 3):
            result = optimum(*permutation(volume, rep))
            rows.append(dict(volume=volume, nominal=B, rep=rep, **result))
        print("Checked arbitrary ties through replicate", rep, flush=True)
    args.out.mkdir(exist_ok=True, parents=True)
    write(args.out / "exact-map-weak.csv", rows)
    write(args.out / "exact-map-weak-summary.csv", list(summarize(rows)))
