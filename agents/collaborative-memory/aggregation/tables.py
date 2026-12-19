"""Count-only estimation for fixed-dimensional binary releases (paper, §1).

Items are numbered from zero. Each nonempty item set is a bit mask.
Only release() takes raw data. A design is encoded by finest group sizes
and a vector of cell IDs per counted conjunction, one ID per finest group.
"""

from dataclasses import dataclass
from functools import reduce
from itertools import combinations
from operator import or_

import numpy as np


def subsets(mask):
    """Nonempty subsets, including mask, in descending numerical order."""
    part = mask
    while part:
        yield part
        part = (part - 1) & mask


def masks(d, r):
    for order in range(1, r + 1):
        for items in combinations(range(d), order):
            yield sum(1 << item for item in items)


def covers(target, available):
    """Enumerate inclusion-minimal covers by the available item sets."""
    options = sorted(s for s in available if s | target == target)

    def visit(selected, remaining, covered):
        if covered == target:
            if all(
                reduce(or_, (z for z in selected if z != s), 0) != target
                for s in selected
            ):
                yield tuple(sorted(selected))
            return
        first = (target ^ covered) & -(target ^ covered)
        later = list(remaining)
        for s in remaining:
            if s & first:
                later.remove(s)
                yield from visit(selected + (s,), later, covered | s)

    yield from visit((), options, 0)


@dataclass(frozen=True)
class Design:
    sizes: np.ndarray
    cells: dict

    def __post_init__(self):
        if self.sizes.ndim != 1 or not len(self.sizes) or min(self.sizes) <= 0:
            raise ValueError("empty group")
        if self.sizes.dtype.kind not in "iu" or not self.cells:
            raise ValueError("expected integer group sizes and a family of counts")
        d = max(self.cells).bit_length()
        fine = np.arange(len(self.sizes))
        for j in range(d):
            if not np.array_equal(self.cells[1 << j], fine):
                raise ValueError("singletons require finest-group counts")
        for s, col in self.cells.items():
            if not s or col.shape != self.sizes.shape or col.dtype.kind not in "iu":
                raise ValueError("invalid cell map")
            if not np.array_equal(np.unique(col), np.arange(int(col.max()) + 1)):
                raise ValueError("nonconsecutive cell labels")

    @classmethod
    def multiscale(cls, sizes, d, local=1, pooled=2):
        if not 1 <= local <= pooled <= d:
            raise ValueError("invalid orders")
        groups = np.arange(len(sizes))
        cells = {
            s: groups if s.bit_count() <= local else np.zeros_like(groups)
            for s in masks(d, pooled)
        }
        return cls(np.asarray(sizes), cells)

    def release(self, rows):
        """Rows are in public group order. Return plain integer counts."""
        rows = np.asarray(rows)
        if rows.shape != (self.sizes.sum(), max(self.cells).bit_length()):
            raise ValueError("shape does not agree with the design")
        if not np.isin(rows, [0, 1]).all():
            raise ValueError("only binary data")
        start = np.cumsum(self.sizes) - self.sizes
        result = {}
        for s, col in self.cells.items():
            match = np.all(rows[:, [i for i in range(rows.shape[1]) if s >> i & 1]], axis=1)
            per_group = np.add.reduceat(match, start, dtype=np.int64)
            vals = np.zeros(int(col.max()) + 1, dtype=np.int64)
            np.add.at(vals, col, per_group)
            result[s] = vals
        return result

    def cell_sizes(self, s):
        col = self.cells[s]
        return np.bincount(col, weights=self.sizes)[col]

    def kernel(self, sets):
        """Return dot-product weights and normalized overlaps per group."""
        cols = np.column_stack([self.cells[s] for s in sets])
        _, index = np.unique(cols, axis=0, return_inverse=True)
        index = index.reshape(-1)
        overlap = np.bincount(index, weights=self.sizes)[index]
        denom = np.sqrt(np.prod([self.cell_sizes(s) for s in sets], axis=0))
        return self.sizes / denom, overlap / denom

    def weight(self, sets):
        left, right = self.kernel(sets)
        return float(left @ right)

    def best(self, target):
        return max(covers(target, self.cells), key=self.weight)

    def estimate(self, counts, cover, clip=True):
        """Contract only nonempty cell intersections, with optional batch axes.

        Each counts[s] ends in an axis of distinct cells. The recurrence for
        exp chooses the part of a partition containing the least index. For
        fixed d it uses memory linear in the number of fine groups.
        """
        if not cover or len(set(cover)) != len(cover):
            raise ValueError("expected a nonempty collection of distinct counts")
        scaled = {
            1 << i: np.asarray(counts[s])[..., self.cells[s]] / np.sqrt(self.cell_sizes(s))
            for i, s in enumerate(cover)
        }
        centered, coef, cumulants, moments = {0: 1.0}, {}, {}, {0: 1.0}
        for j in range(1, 1 << len(cover)):
            pivot = j & -j
            parts = [m for m in subsets(j) if m & pivot]
            sets = tuple(s for i, s in enumerate(cover) if (j >> i) & 1)
            weights, kernel = self.kernel(sets)
            residual = scaled[pivot] * centered[j ^ pivot]
            for part in parts[1:]:
                residual = residual - coef[part] * centered[j ^ part]
            cumulants[j] = (residual @ weights) / (kernel @ weights)
            coef[j] = np.asarray(cumulants[j])[..., None] * kernel
            centered[j] = residual - coef[j]
            moments[j] = sum(cumulants[m] * moments[j ^ m] for m in parts)
        value = moments[(1 << len(cover)) - 1]
        return np.clip(value, 0.0, 1.0) if clip else value
