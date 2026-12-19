"""Exact conditional answer-map lengths for the b=8 releases in plan.md.

All local counts, tables and answer maps stay in memory. The decoder takes
only group sizes and Grams. See exact-map.md for the model and checks.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

from enhance import BINARY, TRIPLE, augment, support
from evaluate import (
    D, IDS, PAIRS, REST, SEED, SIG, TRIPLES, cells, grouped, panel, write,
)


B = 8
LEFT, RIGHT = np.array(PAIRS).T
CELL_CODES = 2 * BINARY[:, LEFT] + BINARY[:, RIGHT]
INDICATORS = np.eye(4, dtype=np.int64)[CELL_CODES].reshape(len(BINARY), -1)


def pair_cells(gram, size):
    """Counts of 00, 01, 10 and 11 on every unordered pair."""
    both = gram[LEFT, RIGHT]
    a, b = gram[LEFT, LEFT], gram[RIGHT, RIGHT]
    return np.column_stack((size - a - b + both, b - both, a - both, both))


def enumerate_triples(atoms, target):
    """One vector per feasible histogram. Include repeated atoms and zeros."""
    if len(atoms):
        uses = INDICATORS[atoms]
        degree = uses.sum(axis=0)
        if np.any(target < 0) or np.any((degree == 0) & (target != 0)):
            return
        # Every indicator covered by exactly one active atom fixes its
        # multiplicity. Any disagreement appears as a nonzero residual.
        single = degree == 1
        if single.any():
            forced = uses[:, single]
            ix = forced.any(axis=1)
            count = target[single][forced[ix].argmax(axis=1)]
            shift = count @ TRIPLE[atoms[ix]]
            target = target - count @ uses[ix]
            atoms = atoms[~ix]
        else:
            upper = np.where(uses, target, target.max() + 1).min(axis=1)
            pick = upper.argmin()
            rest = np.delete(atoms, pick)
            for count in range(int(upper[pick]) + 1):
                for h in enumerate_triples(rest, target - count * uses[pick]):
                    yield h + count * TRIPLE[atoms[pick]]
            return
        for h in enumerate_triples(atoms, target):
            yield h + shift
        return
    if not target.any():
        yield np.zeros(TRIPLES, dtype=np.int64)


def local_choices(grams, sizes):
    origin = np.zeros(TRIPLES, dtype=np.int64)
    changes = []
    histogram_counts = Counter()
    for gram, size in zip(grams, sizes, strict=True):
        atoms = support(augment(gram, size))
        triples = np.array(list(enumerate_triples(atoms, pair_cells(gram, size).ravel())))
        if len(triples) == 0:
            raise AssertionError("empty release fiber")
        histogram_counts[len(triples)] += 1
        origin += triples[0]
        if len(triples) > 1:
            diffs = np.unique(triples - triples[0], axis=0)
            if len(diffs) > 1:
                changes.append(diffs)
    return origin, changes, histogram_counts


def scores_and_weights(gram, size, origin):
    base = np.stack([
        cells(gram[None], np.array([size]), a, b, rest)[1][0]
        for (a, b), rest in zip(PAIRS, REST, strict=True)
    ])
    return base + SIG[None, :, None] * origin[IDS][:, None, :], pair_cells(gram, size)


def score_gaps(scores, changes):
    """Entry i,j equals min over the entire fiber of score(i)-score(j)."""
    gaps = scores[..., :, None] - scores[..., None, :]
    for diffs in changes:
        vals = diffs[:, IDS]
        lower = (vals[..., :, None] - vals[..., None, :]).min(axis=0)
        gaps[:, (0, 3)] += lower[:, None]
        gaps[:, (1, 2)] += lower.transpose(0, 2, 1)[:, None]
    return gaps


def masks(gaps):
    # i must beat each earlier action j strictly under the canonical rule.
    earlier = np.tri(D - 2, k=-1, dtype=np.int64)
    optimal = (gaps >= 0).all(axis=-1)
    fixed = (gaps >= earlier).all(axis=-1)
    possible = (-gaps.swapaxes(-1, -2) >= earlier).all(axis=-1)
    assert possible.any(axis=-1).all()
    assert np.array_equal(fixed.any(axis=-1), possible.sum(axis=-1) == 1)
    return optimal, fixed, possible


def compact(scores, changes, possible):
    """Each unresolved cell on these releases has just two contenders.

    Store the score of the later contender minus the earlier, so a
    positive gap selects the later one and zero selects the earlier.
    """
    lengths = possible.sum(axis=-1)
    if lengths.max() > 2:
        raise ValueError("the binary gap reduction needs at most two contenders")
    p, cell = np.nonzero(lengths == 2)
    a, b = np.nonzero(possible[p, cell])[1].reshape(-1, 2).T
    start = scores[p, cell, b] - scores[p, cell, a]
    options = []
    for delta in changes:
        raw = SIG[cell] * (delta[:, IDS[p, b]] - delta[:, IDS[p, a]])
        if raw.any():
            options.append(np.unique(raw, axis=0))
    # Duplicate an option to use a rectangular array. This preserves
    # feasibility, which is all we need from the resulting array.
    width = max(map(len, options), default=0)
    padded = np.zeros((len(options), width, len(start)), dtype=np.int64)
    for j, vals in enumerate(options):
        padded[j] = vals[np.arange(width) % len(vals)]
    return start, padded


def feasible_losses(loss, cap):
    """Pick one row per block with componentwise total at most cap."""
    if (cap < 0).any():
        return False
    while len(loss):
        # Losses are nonnegative. A row exceeding a cap can never be
        # used. Replace it by a surviving row before discarding columns.
        allowed = (loss <= cap).all(axis=-1)
        if not allowed.any(axis=1).all():
            return False
        block, bad = np.nonzero(~allowed)
        if len(block):
            loss = loss.copy()
            loss[block, bad] = loss[block, allowed.argmax(axis=1)[block]]
            floor = loss.min(axis=1)
            cap = cap - floor.sum(axis=0)
            if (cap < 0).any():
                return False
            loss -= floor[:, None]
        # A common zero row resolves a whole block. A column whose
        # worst total is within budget constrains no choice.
        keep = (loss != 0).any(axis=-1).all(axis=1)
        loss = loss[keep]
        if not len(loss):
            return True
        total = loss.max(axis=1).sum(axis=0)
        active = total > cap
        if not active.any():
            return True
        if not active.all():
            cap = cap[active]
            loss = loss[:, :, active]
            continue
        if len(block):
            continue
        # For any nonnegative integer weights the minimum weighted
        # loss per block gives a necessary joint inequality.
        weight = 128 // (1 + cap)
        cost = loss @ weight
        if cost.min(axis=1).sum() > cap @ weight:
            return False
        # Exhaust all distinct choices, trying cheap ones first.
        i = (cost.max(axis=1) - cost.min(axis=1)).argmax()
        rest = np.delete(loss, i, axis=0)
        tried = set()
        for row in loss[i, cost[i].argsort()]:
            key = tuple(row)
            if key not in tried and feasible_losses(rest, cap - row):
                return True
            tried.add(key)
        return False
    return True


def possible_maps(start, options):
    """Enumerate jointly feasible sign patterns of the integer gaps."""
    for code in product((-1, 1), repeat=len(start)):
        sign = np.array(code, dtype=np.int64)
        delta = sign * options
        top = delta.max(axis=1) if len(options) else np.zeros((0, len(start)), dtype=np.int64)
        cap = sign * start + top.sum(axis=0) - (sign == 1)
        if feasible_losses(top[:, None] - delta, cap):
            yield code


def permutation(volume, rep):
    x = panel(volume).astype(np.int64)
    n = len(x)
    assert n == {2: 23494, 3: 24904}[volume]
    rand = np.random.default_rng([SEED, volume, B, rep])
    return grouped(x[rand.permutation(n)], n // B)


def decode(grams, sizes):
    origin, changes, counts = local_choices(grams, sizes)
    scores, weights = scores_and_weights(grams.sum(axis=0), sizes.sum(), origin)
    gaps = score_gaps(scores, changes)
    optimal, fixed, possible = masks(gaps)
    start, options = compact(scores, changes, possible)
    maps = list(possible_maps(start, options))
    assert maps
    assert np.all(np.ptp(np.array(maps), axis=0) == 2)
    advised = optimal.any(axis=-1)
    canonical = fixed.any(axis=-1)
    lower = sum((d.min(axis=0) for d in changes), np.zeros_like(origin))
    upper = sum((d.max(axis=0) for d in changes), np.zeros_like(origin))
    per_cell_bits = len(start)
    bits = (len(maps) - 1).bit_length()
    return dict(
        groups=len(sizes), profiles=int(sizes.sum()),
        available_bits=55 * sum(int(t).bit_length() for t in sizes[1:]),
        request_total=weights.sum(), unique_histogram_groups=counts[1],
        unique_triple_groups=len(grams) - len(changes),
        max_histograms=max(counts), triple_singletons=(lower == upper).sum(),
        width=(upper - lower).mean() / sizes.sum(),
        advised_cells=advised.sum(), advised_requests=weights[advised].sum(),
        advised_certified=weights[advised].sum() / weights.sum(),
        smallest_cells=canonical.sum(), smallest_requests=weights[canonical].sum(),
        smallest_certified=weights[canonical].sum() / weights.sum(),
        changing_groups=len(options), per_cell_maps=2**per_cell_bits,
        per_cell_bits=per_cell_bits, maps=len(maps), bits=bits,
        bits_saved=per_cell_bits - bits,
    )


def summarize(rows):
    for volume in (2, 3):
        group = [row for row in rows if row["volume"] == volume]
        for key in group[0]:
            if key in {"rep", "volume", "nominal"}:
                continue
            data = np.array([row[key] for row in group])
            yield dict(volume=volume, nominal=B, reps=len(group), field=key,
                       minimum=data.min(), maximum=data.max(), mean=data.mean(),
                       se=data.std(ddof=1) / np.sqrt(len(group)) if len(group) > 1 else "")


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    cli.add_argument("--reps", type=int, choices=range(1, 33), default=32)
    args = cli.parse_args()
    rows = []
    for rep in range(args.reps):
        for volume in (2, 3):
            result = decode(*permutation(volume, rep))
            rows.append(dict(volume=volume, nominal=B, rep=rep, **result))
        print("Completed both volumes through replicate", rep, flush=True)
    args.out.mkdir(exist_ok=True, parents=True)
    write(args.out / "exact-map.csv", rows)
    write(args.out / "exact-map-summary.csv", list(summarize(rows)))
