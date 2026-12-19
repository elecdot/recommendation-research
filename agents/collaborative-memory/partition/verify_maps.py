"""Independent integer review of b=8 maps. Prints only release-level totals."""

from argparse import ArgumentParser
import csv
from hashlib import sha256
from itertools import combinations, product
from math import ceil, isclose, log2, prod
import os
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[2] / "artifacts/collaborative-memory/aggregation"
FILES = {
    2: (23494, "9dbe43dc5e6d0a1b15fd78713e223041ab73ad9cdc1bcf9b7045a7ca0432ff90"),
    3: (24904, "0576cb0971b221151a701e5e1bb0222d5e1741397a4f52811c1623f6883c0381"),
}

# All possible rows are public. Each covers 45 of the 180 request cells.
ALPHABET = np.array(list(product((0, 1), repeat=10)), dtype=np.int8)
PAIR = list(combinations(range(10), 2))
TARGETS = np.array([[j for j in range(10) if j not in pair] for pair in PAIR])
I, J = np.array(PAIR).T
CELLS = 4 * np.arange(45) + 2 * ALPHABET[:, I] + ALPHABET[:, J]
TOUCHED = CELLS.tolist()
MASK = [0] * 180
for atom, addresses in enumerate(TOUCHED):
    for address in addresses:
        MASK[address] |= 1 << atom
HITS = np.zeros((1024, 180, 8), dtype=np.int8)
HITS[np.arange(1024)[:, None], CELLS] = ALPHABET[:, TARGETS]
TRIPLES = list(combinations(range(10), 3))
THREES = ALPHABET[:, TRIPLES].prod(axis=-1)


def histograms(counts, size):
    """Remove a row covering a required cell. Branch on the least such row."""
    live = (1 << 1024) - 1
    for i, count in enumerate(counts):
        if count == 0:
            live &= ~MASK[i]

    def visit(left, pool, rows):
        if not left:
            assert not any(counts)
            yield tuple(sorted(rows))
            return
        if not pool:
            return
        smallest = 1025
        multiplicity = 1
        for i, count in enumerate(counts):
            if count:
                candidates = pool & MASK[i]
                number = candidates.bit_count()
                if not number:
                    return
                if number < smallest:
                    smallest = number
                    domain = candidates
                    if number == 1:
                        multiplicity = count
                        break

        while domain:
            bit = domain & -domain
            row = bit.bit_length() - 1
            scope = TOUCHED[row]
            if all(counts[i] >= multiplicity for i in scope):
                remaining = pool
                for i in scope:
                    counts[i] -= multiplicity
                    if not counts[i]:
                        remaining &= ~MASK[i]
                yield from visit(left - multiplicity, remaining, rows + (row,) * multiplicity)
                for i in scope:
                    counts[i] += multiplicity
            # A later branch has a larger least row covering this cell.
            pool ^= bit
            domain ^= bit

    yield from visit(size, live, ())


def possible(d, y):
    """Can one option per block make every coordinate of d + sum(y) >= 0?

    An accepted point is an integer witness. A rejected node has an integer
    separating direction or is exhausted by branching on one entire block.
    """
    if not len(y):
        return bool((d >= 0).all())
    best = y.max(axis=1)
    take = (y == best[:, None]).all(axis=-1).any(axis=-1)
    d = d + best[take].sum(axis=0)
    y = y[~take]
    if not len(y):
        return bool((d >= 0).all())
    blocks, options, dim = y.shape
    index = np.arange(blocks)
    # First try short integer separating directions and their maximizers.
    w = np.ones_like(d)
    for _ in range(8):
        pick = (y @ w).argmax(axis=1)
        surplus = d + y[index, pick].sum(axis=0)
        if (surplus >= 0).all():
            return True
        if surplus @ w < 0:
            return False
        w = np.maximum(0, w - surplus)

    # Relax the block selectors to probability vectors. Maximize the
    # smallest surplus. Floating point can only propose, never decide.
    cost = np.zeros(blocks * options + 1)
    cost[-1] = -1
    bounds = [(0, None)] * (blocks * options) + [(None, None)]
    le = np.column_stack((-y.reshape(-1, dim).T, np.ones(dim)))
    eq = np.column_stack((np.eye(blocks).repeat(options, axis=1), np.zeros(blocks)))
    lp = linprog(cost, le, d, eq, np.ones(blocks), bounds=bounds, method="highs")
    branch = 0
    order = np.arange(options)
    if lp.success:
        selector = lp.x[:-1].reshape(blocks, options)
        if (d + y[index, selector.argmax(axis=1)].sum(axis=0) >= 0).all():
            return True
        weights = np.clip(-lp.ineqlin.marginals, 0, 1)
        if np.isfinite(weights).all():
            w = np.rint(weights * (1 << 20)).astype(np.int64)
            if d @ w + (y @ w).max(axis=1).sum() < 0:
                return False
        branch = selector.max(axis=1).argmin()
        order = (-selector[branch]).argsort()
    rest = np.delete(y, branch, axis=0)
    return any(possible(d + y[branch, i], rest) for i in order)


def joint(base, alternatives, survivors):
    # Each survivor beats each rival somewhere. Test actual attainability
    # jointly over all requests. For these files at most two survive.
    lengths = survivors.sum(axis=1)
    assert np.isin(lengths, [1, 2]).all()
    varying = np.flatnonzero(lengths == 2)
    early, late = np.nonzero(survivors[varying])[1].reshape(-1, 2).T

    def gap(h):
        return h[..., varying, late] - h[..., varying, early]

    deltas = [gap(h) for h in alternatives]
    blocks = [h for h in deltas if h.any()]
    width = max(map(len, blocks), default=1)
    y = np.zeros((len(blocks), width, len(varying)), dtype=np.int64)
    for j, h in enumerate(blocks):
        y[j, :len(h)] = h  # zero is the reference option of every block
    count = 0
    observed = np.zeros((2, len(varying)), dtype=bool)
    for choices in product((0, 1), repeat=len(varying)):
        x = np.array(choices, dtype=np.int64)
        sign = 2 * x - 1
        # Later must win by at least one. Earlier may tie.
        if possible(sign * gap(base) - x, sign * y):
            observed[x, np.arange(len(x))] = True
            count += 1
    assert count and observed.all()
    return count, len(blocks), len(varying)


def review(rows, audit=None):
    groups = np.array_split(rows, len(rows) // 8)
    max_hist = unique = 0
    total = np.zeros((180, 8), dtype=np.int64)
    requests = np.zeros(180, dtype=np.int64)
    width = np.zeros(120, dtype=np.int64)
    changes = []
    for group in groups:
        table = np.bincount(CELLS[group].ravel(), minlength=180)
        requests += table
        solutions = list(histograms(table.tolist(), len(group)))
        assert len(set(solutions)) == len(solutions)
        assert tuple(sorted(group)) in solutions  # audit only
        if audit is not None:
            audit(group, solutions)
        max_hist = max(max_hist, len(solutions))
        unique += int(len(solutions) == 1)
        total += HITS[list(solutions[0])].sum(axis=0)
        if len(solutions) > 1:
            h = HITS[np.array(solutions)].sum(axis=1)
            width += np.ptp(THREES[np.array(solutions)].sum(axis=1), axis=0)
            if np.any(h != h[0]):
                changes.append(h - h[0])

    # Worst score advantage of challenger i over incumbent j. Ties go
    # to the smaller index via the exact integer ordering 8*hits - index.
    advantage = total[:, :, None] - total[:, None, :]
    for h in changes:
        advantage += (h[:, :, :, None] - h[:, :, None, :]).max(axis=0)
    priority = np.arange(8)
    strict = 8 * advantage + priority[None, :] - priority[:, None]
    advised = (advantage.max(axis=1) == 0).any(axis=1)
    pinned = (strict.max(axis=1) == 0).any(axis=1)
    survivors = strict.min(axis=2) == 0
    if audit is not None:
        lo, hi = total.copy(), total.copy()
        for h in changes:
            lo += h.min(axis=0)
            hi += h.max(axis=0)
        audit.exact_endpoints = lo, hi
    maps, changing, cells = joint(total, changes, survivors)
    assert (pinned <= advised).all() and pinned.sum() == 180 - cells
    assert requests.sum() == 45 * len(rows) and requests.min() > 0
    bits = (maps - 1).bit_length()
    return dict(
        profiles=len(rows), groups=len(groups), request_total=int(requests.sum()),
        available_bits=55 * sum(ceil(log2(len(g) + 1)) for g in groups[1:]),
        unique_histogram_groups=unique, unique_triple_groups=len(groups) - len(changes),
        max_histograms=max_hist, triple_singletons=int((width == 0).sum()),
        width=width.mean() / len(rows), changing_groups=changing,
        advised_cells=int(advised.sum()), advised_requests=int(requests[advised].sum()),
        advised_certified=requests[advised].sum() / requests.sum(),
        smallest_cells=int(pinned.sum()), smallest_requests=int(requests[pinned].sum()),
        smallest_certified=requests[pinned].sum() / requests.sum(),
        per_cell_maps=1 << cells, per_cell_bits=cells, maps=maps, bits=bits,
        bits_saved=cells - bits,
    )


class IntervalAudit:
    """Optional checks of the other two scripts, separate from map counting."""

    codes = 8 * np.arange(120) + ALPHABET[:, TRIPLES] @ np.array([4, 2, 1])
    ids = np.repeat([[TRIPLES.index(tuple(sorted((i, j, k)))) for k in rest]
                     for (i, j), rest in zip(PAIR, TARGETS, strict=True)], 4, axis=0)
    polarity = np.tile([1, -1, -1, 1], 45)[:, None]

    def __init__(self):
        self.bounds = np.zeros((2, 2, 120), dtype=np.int64)
        self.extra = self.groups = self.completed = self.skipped = 0

    def __call__(self, group, solutions):
        from enhance import tighten
        from evaluate import feasible

        n = len(group)
        rows = ALPHABET[group].astype(np.int64)
        gram = rows.T @ rows
        counts = np.bincount(self.codes[group].ravel(), minlength=960).reshape(120, 8)
        # Only the parity move preserves all three two-column margins.
        lo = counts[:, 7] - counts[:, [1, 2, 4, 7]].min(axis=1)
        hi = counts[:, 7] + counts[:, [0, 3, 5, 6]].min(axis=1)
        assert np.array_equal([lo, hi], feasible(gram, n))
        a, b, support_size = tighten(gram, n)
        h = THREES[np.array(solutions)].sum(axis=1)
        assert ((lo <= a) & (a <= h) & (h <= b) & (b <= hi)).all()
        self.extra += int((b - a - np.ptp(h, axis=0)).sum())
        self.bounds += [[lo, hi], [a, b]]
        self.groups += 1
        self.completed += int(np.array_equal(a, b))
        self.skipped += int(support_size > 96)

    @staticmethod
    def losses(lower, upper):
        loss = upper[:, :, None] - lower[:, None, :]
        j = np.arange(8)
        loss[:, j, j] = 0
        canonical = (8 * loss + j[None, :] - j[:, None]).max(axis=1) == 0
        return loss.max(axis=1), canonical.any(axis=1)

    def compare(self, rows, ref):
        freq = np.bincount(rows, minlength=1024)
        truth = (freq @ HITS.reshape(1024, -1)).reshape(180, 8)
        triple = freq @ THREES
        weights = np.bincount(CELLS[rows].ravel(), minlength=180)
        denom = 45 * len(rows)
        left, right = self.exact_endpoints
        _, exact_pinned = self.losses(left, right)
        for method, (lo, hi) in zip(("deterministic", "full_deterministic"),
                                    self.bounds, strict=True):
            a = truth + self.polarity * (lo - triple)[self.ids]
            b = truth + self.polarity * (hi - triple)[self.ids]
            lower, upper = np.minimum(a, b), np.maximum(a, b)
            loss, pinned = self.losses(lower, upper)
            assert (lower <= left).all() and (right <= upper).all()
            assert (pinned <= exact_pinned).all()
            common = loss == 0
            ix = (np.arange(180), (lower + upper).argmax(axis=1))
            contenders = (upper >= lower.max(axis=1, keepdims=True)).sum(axis=1)
            length = (prod(map(int, contenders)) - 1).bit_length()
            checks = dict(
                width=(hi - lo).mean() / len(rows), singleton=(lo == hi).mean(),
                advised_certified=weights[common.any(axis=1)].sum() / denom,
                smallest_certified=weights[pinned].sum() / denom,
                selected_certified=weights[common[ix]].sum() / denom,
                hit=truth[ix].sum() / denom, oracle=truth.max(axis=1).sum() / denom,
                regret_upper=loss[ix].sum() / denom,
                shortlist_bits=length, exact_bits_with_flag=length + 1, escape=0,
            )
            if method == "full_deterministic":
                # A triple enters three queried pairs, each with four cells.
                assert ((left - lower) + (upper - right)).sum() == 12 * self.extra
                checks.update(full_groups=self.completed / self.groups,
                              skipped_groups=self.skipped / self.groups)
            for field, value in checks.items():
                assert isclose(value, float(ref[method][field]), rel_tol=1e-11), (method, field)
        return int(weights[exact_pinned].sum())


def verify(intervals):
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    with (HERE / "exact-map.csv").open(newline="") as fp:
        table = list(csv.DictReader(fp))
    assert len(table) == 64 and all(row["nominal"] == "8" for row in table)
    expected = {(int(row["volume"]), int(row["rep"])): row for row in table}
    with (HERE / "exact-map-summary.csv").open(newline="") as fp:
        summaries = list(csv.DictReader(fp))
    for volume, (n, digest) in FILES.items():
        path = INPUT / f"jester-{volume}.npy"
        assert sha256(path.read_bytes()).hexdigest() == digest
        scores = np.load(path, allow_pickle=False)
        assert scores.shape == (n, 10) and (np.abs(scores) <= 10).all()
        rows = (scores > 0) @ (1 << np.arange(9, -1, -1))
        results = []
        if intervals:
            reference_boxes = {}
            extra = equal = equal_improved = total_improved = improved_requests = 0
            for filename in ("repeats.csv", f"enhanced-{volume}.csv"):
                with (HERE / filename).open(newline="") as fp:
                    for entry in csv.DictReader(fp):
                        if int(entry["volume"]) == volume and int(entry["nominal"]) == 8:
                            reference_boxes.setdefault(int(entry["rep"]), {})[entry["method"]] = entry
        for rep in range(32):
            rng = np.random.default_rng([401598, volume, 8, rep])
            audit = IntervalAudit() if intervals else None
            result = review(rows[rng.permutation(n)], audit)
            if intervals:
                separate = audit.compare(rows, reference_boxes[rep])
                gain = result["smallest_requests"] - separate
                assert gain >= 0
                extra += audit.extra
                equal += int(audit.extra == 0)
                equal_improved += int(audit.extra == 0 and gain > 0)
                total_improved += int(gain > 0)
                improved_requests += gain
                if rep == 0:
                    print(volume, "rep 0 excess width, joint gain", audit.extra, gain)
            results.append(result)
            reference = expected[volume, rep]
            assert set(reference) == set(result) | {"rep", "volume", "nominal"}
            for key, value in result.items():
                if isinstance(value, int):
                    assert value == int(reference[key]), (volume, rep, key)
                else:
                    assert isclose(value, float(reference[key]), rel_tol=1e-11)
            if rep == 0:
                print(volume, "rep 0 maps, bits", result["maps"], result["bits"], flush=True)
        for field in results[0]:
            [row] = [r for r in summaries if int(r["volume"]) == volume and r["field"] == field]
            assert row["reps"] == "32" and row["nominal"] == "8"
            values = np.array([r[field] for r in results])
            for label, value in (("minimum", values.min()), ("maximum", values.max()),
                                 ("mean", values.mean()), ("se", values.std(ddof=1) / 32**0.5)):
                assert isclose(value, float(row[label]), rel_tol=1e-11), (volume, field, label)
        for field in ("groups", "per_cell_maps", "maps", "bits", "bits_saved"):
            print(volume, "total", field, sum(r[field] for r in results))
        for field in ("advised_certified", "smallest_certified"):
            print(volume, field, "below .95", sum(r[field] < .95 for r in results))
        print(volume, "strict map reduction", sum(r["maps"] < r["per_cell_maps"] for r in results))
        print(volume, "strict bit reduction", sum(r["bits_saved"] > 0 for r in results), flush=True)
        if intervals:
            print(volume, "summed excess width of tightened intervals in counts", extra, flush=True)
            print(volume, "same endpoints, of which improved", equal, equal_improved)
            print(volume, "joint gain over exact endpoints, releases and requests",
                  total_improved, improved_requests, flush=True)


if __name__ == "__main__":
    cli = ArgumentParser()
    cli.add_argument("--intervals", action="store_true", help="also check the two deterministic bounds")
    verify(cli.parse_args().intervals)
