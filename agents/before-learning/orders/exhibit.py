"""Build and exhaustively check the two 102 by 102 binary tables.

Run with --tex to regenerate the data portion of the figure. With no
argument, emit a JSON check of the exact tables used for that figure.
"""

import json
import sys
from fractions import Fraction
from itertools import combinations, groupby, product
from math import comb

import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def build():
    words = np.array(
        sorted(
            (w for w in product((-1, 1), repeat=5) if sum(w) > 0), key=sum, reverse=True
        ),
        dtype=np.int64,
    )
    assert words.shape == (16, 5)
    kappa = np.prod(words, axis=1)
    types = np.r_[np.repeat(np.arange(5), 7), np.arange(5, 21)]
    out = []
    for e in (1, -1):
        coarse = np.block(
            [
                [np.ones((5, 5), dtype=np.int64), words.T],
                [words, e * np.outer(kappa, kappa)],
            ]
        )
        signs = coarse[types][:, types]
        x = (1 + np.block([[signs, -signs], [-signs, signs]])) // 2
        assert np.array_equal(x.T, x)
        assert set(np.unique(x)) == {0, 1}
        assert np.all(x.sum(1) == 51)
        out.append((x, coarse))
    return out


def table_rectangles(table):
    """Merge full runs in both directions, preserving each plotted cell."""
    records = []
    check = np.zeros_like(table)
    for _, rows in groupby(enumerate(table), lambda pair: tuple(pair[1])):
        block = list(rows)
        y0, y1 = len(table) - 1 - block[-1][0], len(table) - block[0][0]
        start = 0
        for value, pixels in groupby(block[0][1]):
            stop = start + len(list(pixels))
            if value:
                records.append((start, y0, stop, y1))
                check[len(table) - y1 : len(table) - y0, start:stop] += 1
            start = stop
    assert np.array_equal(check, table)
    return records


def render(data):
    for label, (x, _) in zip(("Plus", "Minus"), data, strict=True):
        print("\\newcommand{\\panel" + label + "}{%")
        for a, b, c, d in table_rectangles(x):
            print(f"  \\fill[ink] ({a},{b}) rectangle ({c},{d});")
        print("}")


def compare(a, b):
    # The positive copies have only 21 distinct coordinates. Repeating
    # and complementing any of these just embeds the same pattern.
    columns = [7 * k for k in range(5)] + list(range(35, 51))
    for x in (a, b):
        assert np.array_equal(x[:, :51] + x[:, 51:], np.ones((102, 51), dtype=np.int64))
        for i in range(35):
            assert np.array_equal(x[:, i], x[:, columns[i // 7]])
    counts = []
    for r in range(1, 6):
        signs = 2 ** np.arange(r, dtype=np.int64)
        checks = 0
        for subset in combinations(columns, r):
            ha, hb = (np.bincount(x[:, subset] @ signs, minlength=2**r) for x in (a, b))
            assert np.array_equal(ha, hb)
            checks += 1
        assert checks == comb(21, r)
        counts.append(checks)
    case = [0, 7, 14, 21, 28, 35]
    all_ones = [int(x[:, case].all(1).sum()) for x in (a, b)]
    assert all_ones == [36, 35]
    # The independent review uses a different sixth item, with the
    # parity-coordinate word (-1,-1,-1,-1,+1). This is the negative
    # copy of the majority word (+1,+1,+1,+1,-1).
    alternate = [*case[:5], 35 + 5 + 51]
    assert [int(x[:, alternate].all(1).sum()) for x in (a, b)] == [8, 7]
    return counts, all_ones


def optimize(x, coarse):
    # Every optimizer on the unit boxes gives a product of optimizing
    # assignments on the vertices of these boxes. Check uniqueness there.
    mass = np.array([7] * 5 + [1] * 16, dtype=np.int64)
    scores = mass[:, None] * coarse * mass[None, :]
    constant = int(scores.sum())
    optima = 0
    for start in range(0, 2**20, 4096):
        mask = np.arange(start, start + 4096, dtype=np.int64)
        labels = np.ones((4096, 21), dtype=np.int64)
        labels[:, 1:] = 1 - 2 * ((mask[:, None] >> np.arange(20)) & 1)
        field = labels @ scores
        vals = np.abs(field).sum(1)
        assert vals.max() <= constant
        at = vals == constant
        assert np.all(labels[at] == 1) and np.all(field[at] > 0)
        optima += int(at.sum())
    assert optima == 1
    exposure = np.equal.outer(np.arange(102) < 51, np.arange(102) < 51)
    successes = int(x[exposure].sum())
    visits = int(exposure.sum())
    assert Fraction(successes, visits) - Fraction(1, 2) == Fraction(constant, 5202)
    return {
        "plotted_rectangles": len(table_rectangles(x)),
        "best_sign_sum": constant,
        "assignments_checked_up_to_reversal": 2**20,
        "optimal_pairs_up_to_reversal": optima,
        "successes": successes,
        "eligible_cells": visits,
        "gain": str(Fraction(constant, 5202)),
    }


def verify(data):
    (a, _), (b, _) = data
    counts, all_ones = compare(a, b)
    result = [optimize(x, c) for x, c in data]
    gap = Fraction(result[0]["gain"]) - Fraction(result[1]["gain"])
    assert gap == Fraction(4, 289)
    return {
        "side": len(a),
        "changed_cells": int(np.count_nonzero(a != b)),
        "histograms_by_order": counts,
        "distinguishing_six_way_counts": all_ones,
        "tables": result,
        "gain_gap": str(gap),
    }


if __name__ == "__main__":
    tables = build()
    if sys.argv[1:] == ["--tex"]:
        render(tables)
    else:
        print(json.dumps(verify(tables), indent=2))
