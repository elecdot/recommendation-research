"""Independent finite checks of the b=8 exact decoder. No profile export."""

from argparse import ArgumentParser
import csv
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np

from exact_map import (
    D, TRIPLES, compact, enumerate_triples, masks, pair_cells,
    permutation, possible_maps, score_gaps, scores_and_weights,
)
from enhance import augment, support


@lru_cache(None)
def columns(size, count, tied):
    # At still-equal adjacent prefixes, put the 1 before the 0.
    return tuple(mask for mask in range(1 << size)
                 if mask.bit_count() == count and not ((mask >> 1) & ~mask & tied))


def column_solutions(gram, size):
    """Sort rows by one deterministic column order and enumerate extensions."""
    totals = np.diag(gram)
    order = np.minimum(totals, size - totals).argsort()
    wanted = gram[np.ix_(order, order)].tolist()
    states = [((), (1 << (size - 1)) - 1)]
    for i, need in enumerate(wanted):
        new = []
        for prefix, ties in states:
            for mask in columns(size, need[i], ties):
                if all((mask & col).bit_count() == goal
                       for col, goal in zip(prefix, need)):
                    new.append(((*prefix, mask), ties & ~(mask ^ (mask >> 1))))
        states = new
    for solution, _ in states:
        yield [solution[i] for i in order.argsort()]


LEFT, RIGHT = np.triu_indices(D, 1)
REMAINING = np.array([[i for i in range(D) if i != a and i != b]
                      for a, b in zip(LEFT, RIGHT, strict=True)])
POPCOUNT = np.array([i.bit_count() for i in range(512)])


def direct_counts(solutions, size):
    """Count hits by logical intersections of integer bit masks."""
    x = np.array(solutions)
    a, b = x[:, LEFT], x[:, RIGHT]
    both = np.stack([~a & ~b, ~a & b, a & ~b, a & b], axis=2)
    context = both & ((1 << size) - 1)
    hits = context[..., None] & x[:, REMAINING][:, :, None]
    return POPCOUNT[context[0]], POPCOUNT[hits]


def check_local(gram, size):
    atoms = support(augment(gram, size))
    found = list(enumerate_triples(atoms, pair_cells(gram, size).ravel()))
    solutions = list(column_solutions(gram, size))
    moments = [tuple((a & b & c).bit_count() for a, b, c in combinations(cols, 3))
               for cols in solutions]
    if not found or sorted(map(tuple, found)) != sorted(moments):
        raise AssertionError("disagreement in local histogram multiplicities or moments")
    # Line up the first histogram only to use a common origin.
    j = moments.index(tuple(found[0]))
    solutions[0], solutions[j] = solutions[j], solutions[0]
    weights, hits = direct_counts(solutions, size)
    return np.array(found), weights, hits


def dp_possible(start, options, *, strict=False, candidates=None):
    """Independent set DP. No search, branch bound or floating comparisons."""
    if candidates is None:
        candidates = product((-1, 1), repeat=len(start))
    for code in candidates:
        signs = np.array(code, dtype=np.int64)
        threshold = np.ones_like(signs) if strict else signs > 0
        if not len(options):
            if (signs * start >= threshold).all():
                yield code
            continue
        gain = signs * options
        best = gain.max(axis=1)
        cap = signs * start + best.sum(axis=0) - threshold
        if min(cap) < 0:
            continue
        loss = best[:, None] - gain
        loss = loss[(loss > 0).any(axis=-1).all(axis=1)]
        active = loss.max(axis=1).sum(axis=0) > cap
        if not active.any():
            yield code
            continue
        cap = cap[active]
        loss = loss[:, :, active]
        loss = loss[(loss > 0).any(axis=-1).all(axis=1)]
        # Process groups with the most restrictive contributions first.
        order = (loss.max(axis=1) @ (1024 // (1 + cap))).argsort()[::-1]
        pending = loss.max(axis=1).sum(axis=0)
        reachable = {tuple(cap.tolist())}
        for block in loss[order]:
            pending -= block.max(axis=0)
            local = set(map(tuple, block.tolist()))
            limit = tuple(pending.tolist())
            new = set()
            for vec in reachable:
                for choice in local:
                    # Extra headroom above the worst future cost cannot
                    # change any continuation. Saturate the coordinate.
                    after = tuple(min(u - v, w) for u, v, w in zip(vec, choice, limit))
                    if min(after) >= 0:
                        new.add(after)
            reachable = new
            if not reachable or limit in reachable:
                break
        if reachable:
            yield code


def check_synthetic():
    rand = np.random.default_rng(7199)
    for _ in range(400):
        dimension, groups, choices = (int(rand.integers(1, v)) for v in (6, 7, 5))
        options = rand.integers(-2, 3, size=(groups, choices, dimension))
        start = rand.integers(-4, 5, size=dimension)
        brute = set()
        strict = set()
        for index in product(range(choices), repeat=groups):
            value = start + options[np.arange(groups), index].sum(axis=0)
            brute.add(tuple(np.where(value <= 0, -1, 1)))
            if np.all(value != 0):
                strict.add(tuple(np.sign(value)))
        assert brute == set(possible_maps(start, options)) == set(dp_possible(start, options))
        assert strict == set(dp_possible(start, options, strict=True))
    empty = np.empty((0, 0, 0), dtype=np.int64)
    assert list(possible_maps(np.array([], dtype=np.int64), empty)) == [()]


def verify_extensions(start, options, expected):
    """Check the observed extension property without constructing a cover."""
    complete = list(dp_possible(start, options, strict=True))
    assert len(start) == int(expected["unresolved_cells"])
    for field in ("strict_patterns", "maximal_patterns", "messages"):
        assert len(complete) == int(expected[field])
    assert (len(complete) - 1).bit_length() == int(expected["bits"])
    all_patterns = (1 << len(complete)) - 1
    # Each literal (i, s) keeps a subset of the feasible all-strict maps.
    compatible = {(i, s): sum(1 << j for j, code in enumerate(complete) if code[i] == s)
                  for i, s in product(range(len(start)), (-1, 1))}

    def search(first, live, demands):
        if not live:
            # Every obstruction to extension contains an inclusion-minimal
            # one. Test only the minimal ones against the actual integer DP.
            for skip in demands:
                left = all_patterns
                for literal in demands:
                    if literal != skip:
                        left &= compatible[literal]
                if not left:
                    return 0
            ix, signs = zip(*demands)
            assert not list(dp_possible(start[list(ix)], options[:, :, list(ix)],
                                        strict=True, candidates=[signs]))
            return 1
        tested = 0
        for i in range(first, len(start)):
            for s in (-1, 1):
                narrowed = live & compatible[i, s]
                if narrowed != live:
                    tested += search(i + 1, narrowed, (*demands, (i, s)))
        return tested

    assert complete
    return search(0, all_patterns, ())


def check_release(volume, rep, expected, weak_reference):
    grams, sizes = permutation(volume, rep)
    origin = np.zeros(TRIPLES, dtype=np.int64)
    weights = np.zeros((45, 4), dtype=np.int64)
    base = np.zeros((45, 4, 8), dtype=np.int64)
    changes = []
    hit_changes = []
    independent_unique = 0
    for gram, size in zip(grams, sizes, strict=True):
        h, m, hits = check_local(gram, int(size))
        independent_unique += int(len(h) == 1)
        origin += h[0]
        base += hits[0]
        weights += m
        if len(h) > 1:
            changes.append(h - h[0])
            hit_changes.append(hits - hits[0])
    assert independent_unique == int(expected["unique_histogram_groups"])
    scores, counts = scores_and_weights(grams.sum(axis=0), sizes.sum(), origin)
    assert np.array_equal(weights, counts)
    assert np.array_equal(scores, base)
    gaps = score_gaps(scores, changes)
    direct = base[..., :, None] - base[..., None, :]
    for hit in hit_changes:
        direct += (hit[..., :, None] - hit[..., None, :]).min(axis=0)
    assert np.array_equal(direct, gaps)
    optimum, canonical, possible = masks(gaps)
    # Verify the quantifiers by explicit action comparisons.
    eligible = np.ones_like(possible)
    weak = np.ones_like(possible)
    strong = np.ones_like(possible)
    for i, j in product(range(8), repeat=2):
        if i == j:
            continue
        eligible[..., i] &= direct[..., j, i] < int(j > i)
        weak[..., i] &= direct[..., i, j] >= 0
        strong[..., i] &= direct[..., i, j] > int(j < i) - 1
    assert np.array_equal(possible, eligible)
    assert np.array_equal(weak, optimum)
    assert np.array_equal(strong, canonical)
    assert weights[optimum.any(axis=-1)].sum() == int(expected["advised_requests"])
    assert weights[canonical.any(axis=-1)].sum() == int(expected["smallest_requests"])
    start, options = compact(scores, changes, possible)
    i, j = np.nonzero(eligible.sum(axis=-1) == 2)
    low, high = np.where(eligible[i, j])[1].reshape(-1, 2).T
    assert np.array_equal(start, base[i, j, high] - base[i, j, low])
    rows = []
    for hit in hit_changes:
        alt = hit[:, i, j, high] - hit[:, i, j, low]
        if alt.any():
            rows.append(set(map(tuple, alt)))
    assert rows == [set(map(tuple, x)) for x in options]
    patterns = set(dp_possible(start, options))
    assert patterns == set(possible_maps(start, options))
    assert len(patterns) == int(expected["maps"])
    assert (len(patterns) - 1).bit_length() == int(expected["bits"])
    unresolved = ~weak.any(axis=-1)
    weak_candidates = (direct.max(axis=-2) == 0)
    assert np.array_equal(weak_candidates[unresolved], eligible[unresolved])
    keep = unresolved[i, j]
    checked = verify_extensions(start[keep], options[:, :, keep], weak_reference)
    return len(grams), 2 ** len(start), len(patterns), checked


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--csv", type=Path, default=Path(__file__).with_name("exact-map.csv"))
    cli.add_argument("--weak", type=Path, default=Path(__file__).with_name("exact-map-weak.csv"))
    args = cli.parse_args()
    check_synthetic()
    totals = np.zeros(4, dtype=np.int64)
    with args.weak.open(newline="") as fp:
        references = {(int(row["volume"]), int(row["rep"])): row for row in csv.DictReader(fp)}
    seen = set()
    with args.csv.open(newline="") as fp:
        for row in csv.DictReader(fp):
            v, r = int(row["volume"]), int(row["rep"])
            assert v in (2, 3) and 0 <= r < 32 and row["nominal"] == "8"
            assert (v, r) not in seen
            seen.add((v, r))
            totals += check_release(v, r, row, references[v, r])
            if v == 3:
                print("Checked both volumes through replicate", r, flush=True)
    assert seen == set(product((2, 3), range(32)))
    print("Checked groups, candidate patterns, feasible patterns, obstructions", *totals)
