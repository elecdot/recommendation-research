"""Finite checks for the simultaneous clipping construction and winner code."""

from __future__ import annotations

import itertools
import math

import numpy as np


def family(slot, *, t=2, blocks=False, robust=True, top_r=1):
    """slot[i,l,j] chooses the activation batch of candidate j for seed i, layer l."""
    a, layers, m = slot.shape
    h = int(slot.max()) + 1
    width = m // h
    assert all(
        np.all(np.bincount(row, minlength=h) == width)
        for row in slot.reshape(-1, m)
    )
    if blocks:
        assert h == 2 and m % layers == 0
        times = m + 3 + (np.arange(layers)[:, None] + np.arange(2)) * (m // layers)
    else:
        assert layers * h <= m
        times = width + 2 + np.arange(layers * h).reshape(layers, h)
    # A, S, C, P, R are disjoint sets of item IDs.
    a_ids = np.arange(a)
    s_ids = a + np.arange(m)
    c_ids = a + m + np.arange(2 * m).reshape(2, m)
    high = a + 3 * m
    padding = []
    d = high
    for col in times.T:
        padding.append(np.arange(d, d + col.max() - width - 1))
        d += len(padding[-1])
    extra = np.arange(d, d + times[-1, 0] - 3)
    d += len(extra)
    rows, mult = [], []

    def add(items, repetitions=1):
        assert len(set(items)) == len(items) and repetitions > 0
        rows.append(items)
        mult.append(repetitions)

    unit = t + 1
    weights = [unit]
    for _ in range(layers):
        weights.append(max(weights[-1] + unit, (2 if robust else 1) * weights[-1]))
    for i, seed in enumerate(a_ids):
        for s in s_ids:
            add([seed, s])
        for batch in np.split(c_ids[0], h):
            add([seed, *batch], unit)
        for l, thresholds in enumerate(times, start=1):
            increment = weights[l] - (weights[l - 2] if l >= 2 else 0)
            for batch, k in enumerate(thresholds):
                active = c_ids[l % 2, slot[i, l - 1] == batch]
                add([seed, *active, *padding[batch][: k - width - 1]], increment)
    for j, seed in enumerate(s_ids):
        base = [seed, *c_ids[:, j]]
        add(base, 2 * unit)
        for l, k in enumerate(times[:, 0], start=1):
            add([*base, *extra[: k - 3]], 2 * (weights[l] - weights[l - 1]))
    if top_r > 1:
        for seed in s_ids:
            add([seed, *range(d, d + top_r - 1)], 4 * weights[-1] + t + 1)
    add(list(range(high - 2 * m, d)), sum(mult) + 1)
    d += top_r - 1

    matrix = np.zeros((len(rows), d), dtype=np.int64)
    for row, items in zip(matrix, rows):
        row[items] = 1
    return matrix, np.array(mult), times, (a_ids, s_ids, c_ids)


def gram(matrix, mult):
    return matrix.T @ (matrix * mult[:, None])


def mask_permanent(scores, top_r):
    if top_r > 1:
        extra = top_r - 1
        stronger = scores[:, -extra:].min(axis=1)
        assert np.all(stronger > scores[:, :-extra].max(axis=1))
        scores[:, -extra:] = -1


def verify(slot, *, t=2, blocks=False, robust=True, top_r=1):
    x, mult, times, (a_ids, s_ids, c_ids) = family(
        slot, t=t, blocks=blocks, robust=robust, top_r=top_r
    )
    g = gram(x, mult)
    order = np.argsort(-g.diagonal(), kind="stable")
    rank = np.zeros_like(x)
    rank[:, order] = x[:, order].cumsum(axis=1) * x[:, order]
    hist = np.zeros((x.shape[1], x.shape[1] + 1), dtype=np.int64)
    row, col = np.nonzero(x)
    np.add.at(hist, (col, rank[row, col]), mult[row])
    a, layers, m = slot.shape
    queries = np.array(list(itertools.product(a_ids, s_ids)))
    qs = np.arange(a * m)
    first = int(times[0, 0])
    last = int(times[-1, -1])
    results = []
    switches = np.take_along_axis(times[None, :, :], slot, axis=2)
    for k in list(range(first, last + 1)) + [x.shape[1]]:
        clipped = x * (rank <= k)
        actual = gram(clipped, mult)
        scores = actual[queries[:, 0]] + actual[queries[:, 1]]
        scores[qs[:, None], queries] = -1
        mask_permanent(scores, top_r)
        top = scores.argmax(axis=1)
        lead = scores[qs, top]
        scores[qs, top] = -1
        runner = scores.max(axis=1)
        which = (switches <= k).sum(axis=1) % 2
        expect = c_ids[which, np.arange(m)]
        np.testing.assert_array_equal(top.reshape(a, m), expect)
        assert np.all(lead - runner >= t + 1)
        if robust:
            assert np.all(20 * (lead - runner) >= lead + runner)
        if k == x.shape[1]:
            # The two-item bridge has no eligible companion. Every other
            # history can reduce a particular score by at most one.
            both = x[:, queries[:, 0]] + x[:, queries[:, 1]] == 2
            assert np.all(x[both.any(axis=1)].sum(axis=1) == 2)
        if k < last:
            results.append(which)
    return g, hist, np.stack(results), mult.sum(), x.shape[1]


def small_fibers():
    # Exhaust every balanced map for m=4, H=2, a=2 and two layers.
    patterns = []
    for pos in itertools.combinations(range(4), 2):
        f = np.zeros(4, dtype=int)
        f[list(pos)] = 1
        patterns.append(f)
    fibers = {}
    for rows in itertools.product(patterns, repeat=4):
        slot = np.array(rows).reshape(2, 2, 4)
        g, hist, flips, n, d = verify(slot, blocks=True)
        key = (g.tobytes(), hist.tobytes())
        faces = fibers.setdefault(key, set())
        faces.add(flips.tobytes())
    assert sum(map(len, fibers.values())) == 6**4
    print(
        f"balanced worlds={6**4}, d={d}, n={n}, distinct (G,hist)={len(fibers)}, "
        f"largest fiber={max(map(len, fibers.values()))}"
    )
    f = np.array([[0, 0, 1, 1], [0, 1, 0, 1]])
    slot = np.stack([f, 1 - f])
    g1, h1, y1, _, _ = verify(slot, blocks=True)
    g2, h2, y2, _, _ = verify(1 - slot, blocks=True)
    np.testing.assert_array_equal(g1, g2)
    np.testing.assert_array_equal(h1, h2)
    assert np.all(y1 != y2)
    print(f"paired worlds disagree on {y1.size}/{y1.size} encoded query-cap pairs")


def check_binary_search():
    rng = np.random.default_rng(20261219)
    for h, m, layers in [(2, 8, 4), (4, 16, 3), (8, 32, 4)]:
        slot = np.stack(
            [rng.permutation(m) % h for _ in range(3 * layers)]
        ).reshape(3, layers, m)
        for robust, top_r in itertools.product((True, False), (1, 3)):
            _, _, winners, _, _ = verify(slot, robust=robust, top_r=top_r)
            for i, l, j in np.ndindex(slot.shape):
                s = slot[i, l, j]
                for p in range(h.bit_length() - 1):
                    cut = ((s >> (p + 1)) << (p + 1)) + (1 << p) - 1
                    observed = winners[h * l + cut, i, j]
                    assert int(observed == l % 2) == (s >> p) % 2
    print("prefix decoding passed for H=2,4,8, r=1,3 with geometric and linear scores")


def thresholds(values, levels, t=2, top_r=1):
    m = values.shape[0]
    assert values.shape == (m, m, m) and levels % 2 == 0 and levels <= m
    # The three padding pools have disjoint supports.
    aa = np.arange(m)
    ss = m + np.arange(m)
    ww = 2 * m + np.arange(levels)
    cc = 2 * m + levels + np.arange(2 * m).reshape(2, m)
    p, r, q = (4 * m + levels + np.arange(6 * m)).reshape(3, 2 * m)
    d = 10 * m + levels
    rows, copies = [], []

    def add(items, count):
        assert count >= 0
        if count:
            rows.append(items)
            copies.append(count)

    for triplet in itertools.product(aa, ss, ww):
        add(list(triplet), 1)
    for j in range(m):
        add([ss[j], *cc[:, j]], 8 * m)
    last = 0
    accumulated = 0
    units, totals = [], []
    for layer in range(1, m + 1):
        k = m + 2 + layer
        unit = (t + 1) * math.ceil(math.log(m) * m ** (layer / (4 * m)))
        delta = unit * levels
        accumulated += delta
        units.append(unit)
        totals.append(accumulated)
        for i in range(m):
            for part in range(levels):
                sign = (part < values[i, :, layer - 1]).astype(int)
                yes = cc[sign, np.arange(m)]
                no = cc[1 - sign, np.arange(m)]
                add([aa[i], *yes, *p[: k - m - 1]], unit)
                add([aa[i], *no, *p[: k - m]], unit)
        for j in range(m):
            add([ss[j], *cc[:, j], *r[: k - 3]], 8 * delta)
        for z in range(levels):
            offset = levels - 2 * z - 1
            add([ww[z], *cc[int(offset > 0)], *q[: k - m - 1]], abs(offset) * (unit - last))
        last = unit
    if top_r > 1:
        for seed in ss:
            add([seed, *range(d, d + top_r - 1)], 20 * (m + accumulated) + t + 1)
    add(list(range(2 * m + levels, d)), sum(copies) + 1)
    d += top_r - 1
    mat = np.zeros((len(rows), d), dtype=np.int64)
    for row, items in zip(mat, rows):
        row[items] = 1
    mult = np.array(copies)
    g = gram(mat, mult)
    order = np.argsort(-g.diagonal(), kind="stable")
    rank = np.zeros_like(mat)
    rank[:, order] = mat[:, order].cumsum(axis=1) * mat[:, order]
    queries = np.array(list(itertools.product(aa, ss, ww)))
    ids = np.arange(len(queries))
    index = np.array(list(itertools.product(range(m), range(m), range(levels))))
    i, j, z = index.T
    for layer in range(1, m + 2):
        cap = m + 2 + layer
        clipped = mat * (rank <= cap)
        scores = gram(clipped, mult)[queries].sum(axis=1)
        scores[ids[:, None], queries] = -1
        mask_permanent(scores, top_r)
        top = scores.argmax(axis=1)
        observed = scores[ids, cc[1, j]] - scores[ids, cc[0, j]]
        if layer <= m:
            diff = units[layer - 1] * (2 * (values[i, j, layer - 1] - z) - 1)
        else:
            diff = units[-1] * (levels - 2 * z - 1)
        np.testing.assert_array_equal(diff, observed)
        np.testing.assert_array_equal(top, cc[(diff > 0).astype(int), j])
        lead = scores[ids, top]
        scores[ids, top] = -1
        second = scores.max(axis=1)
        np.testing.assert_array_equal(lead - second, np.abs(diff))
        assert np.all(lead - second >= t + 1)
        assert np.all((lead - second) * 512 * m * levels >= math.log(m) * (lead + second))
    return g, mult.sum(), totals[-1]


def check_thresholds():
    rng = np.random.default_rng(20261219)
    for m, levels in [(4, 2), (8, 4), (16, 4)]:
        enc = rng.integers(levels, size=(m, m, m))
        for r in (1, 3):
            g1, users, total = thresholds(enc, levels, top_r=r)
            g2, _, _ = thresholds(enc[::-1], levels, top_r=r)
            np.testing.assert_array_equal(g1, g2)
            print(f"three seeds passed for m={m}, levels={levels}, r={r}, n={users}, total={total}")


def check_winner_code():
    # All 3^10 symmetric five-item score tables, including zeroes and ties.
    d = 5
    q = np.array(list(itertools.combinations(range(d), 2)))
    size = 3 ** len(q)
    i, j = q.T
    v = np.arange(size)[:, None] // (3 ** np.arange(len(q))) % 3
    g = np.zeros((size, d, d), dtype=np.int8)
    g[:, i, j] = g[:, j, i] = v
    scores = g[:, i, :] + g[:, j, :]
    scores[:, np.arange(len(q))[:, None], q] = -1
    order = np.argsort(-scores, axis=-1, kind="stable")
    for r in (1, 2):
        winners = np.sort(order[:, :, :r], axis=-1)
        freq = np.zeros_like(g)
        for col, pair in enumerate(q):
            for seed in pair:
                freq[np.arange(size)[:, None], seed, winners[:, col]] += 1
        unique = len(np.unique(winners.reshape(size, -1), axis=0))
        assert unique == len(np.unique(freq.reshape(size, -1), axis=0))
        assert np.all(freq.sum(axis=2) == r * (d - 1))
        print(f"winner code passed for r={r}, {size} score tables, {unique} assignments")


if __name__ == "__main__":
    small_fibers()
    check_binary_search()
    check_thresholds()
    check_winner_code()
