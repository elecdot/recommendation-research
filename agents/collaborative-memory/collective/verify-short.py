"""Independent integer checks for short-histories.md and second-audit.md.

No external data. A row's multiplicity counts distinct users. Canonical row
order is by length, then content. Item names settle ties, also tested in reverse.
"""

from collections import Counter
from itertools import product
from math import ceil, log, log2

import numpy as np


def c(j, side):
    return f"C{int(side)}.{j}"


def w(y, z):
    return f"W{y}.{z}"


def add(rows, count, *items):
    assert count >= 0 and items and len(set(items)) == len(items)
    if count:
        rows[tuple(sorted(items))] += count


def frequencies(rows):
    counts = Counter()
    for row, count in rows.items():
        for item in row:
            counts[item] += count
    return counts


def rebuild(rows, cap, reverse):
    """Accumulate the Gram increments of every prefix of every row."""
    freq = frequencies(rows)
    names = sorted(freq, reverse=reverse)
    ids = {item: i for i, item in enumerate(names)}
    d = len(ids)
    assert sum(rows.values()) <= d**3
    grams = np.zeros((cap + 1, d, d), dtype=np.int64)
    hist = np.zeros((d, cap + 1), dtype=np.int64)
    lengths = Counter()
    bridges = set()
    for row, count in rows.items():
        assert len(row) <= cap
        lengths[len(row)] += count
        if any(x[0] in "CH" for x in row):
            # Any row that affects a boundary winner or permanent member
            # can lower its score by at most one under *any* truncation.
            assert sum(x[0] in "ASW" for x in row) <= 1
        if all(x[0] in "ASW" for x in row):
            bridges.add(frozenset(row))
        order = sorted(row, key=lambda item: (-freq[item], ids[item]))
        prefix = []
        for k, item in enumerate(order, 1):
            v = ids[item]
            hist[v, k] += count
            grams[k, v, v] += count
            for u in prefix:
                grams[k, u, v] += count
                grams[k, v, u] += count
            prefix.append(v)
    grams = grams.cumsum(axis=0)
    assert not np.any(np.triu(grams[1], 1))
    assert np.array_equal(grams[-1].diagonal(), hist.sum(axis=1))
    free = (tuple(names), grams[-1].tobytes(), hist.tobytes(), tuple(sorted(lengths.items())))
    return ids, grams, bridges, free


def equal_three(code, base, b, r):
    n = len(code)
    assert code.shape == (n, n, 1) and n % (3 * base) == 0
    rows = Counter()
    for i, j in product(range(n), repeat=2):
        for z in range(base):
            add(rows, b, f"A{i}", f"S{j}", w((i + j) % (n // base), z))
        x = int(code[i, j, 0])
        values = (2 * (1 - x), 2 * x) if base == 1 else (base - x, x)
        for side, v in enumerate(values):
            add(rows, b * v, f"A{i}", c(j, side), f"F{j}")
            add(rows, b * v, f"A{i}", c(j, 1 - side), f"P{j}")
    for j in range(n):
        for side in range(2):
            count = 3 * base if base > 1 else 3 - side
            add(rows, b * count, f"S{j}", c(j, side), f"U{side}.{j}")
        for h, p in product(range(r - 1), range(5)):
            add(rows, 2 * base * b, f"S{j}", f"H{h}", f"X{h}.{p}.{j}")
        for y, z in product(range(n // base), range(base)):
            e = base - 2 * z - 1
            add(rows, b * abs(e), w(y, z), c(j, e > 0), f"T{j}")
    q = max(frequencies(rows).values()) + 1
    for j in range(0, n, 3):
        for side in range(2):
            add(rows, 2 * q, *(c(j + t, side) for t in range(3)))
        add(rows, q, *(f"P{j + t}" for t in range(3)))
    assert set(map(len, rows)) == {3}
    return rows, q


def bounded(code, base, b, r, cap, m, mode, embed=False):
    """Single-layer, ordinary multilayer and vector-threshold constructions."""
    a, n, layers = code.shape
    scalar = mode == "scalar"
    short = mode == "short"
    assert 1 <= n <= a and n % m == 0 and (not short or layers == 1)
    p = base**layers if mode == "vector" else base
    groups = ceil(a / p)
    rows = Counter()
    for i, j, z in product(range(a), range(n), range(p)):
        third = [w((i + j) % groups, z)] if base > 1 or embed else []
        add(rows, 1, f"A{i}", f"S{j}", *third)
    if short:
        at = [m + 1, cap]
        units = [b]
        permanent = 7 * b if base == 1 else (10 * base + 1) * b
    elif scalar:
        at = list(range(m + 3, 2 * m + 4))
        size = catalogue(a, n, groups, p, r)
        units = [b * ceil(size ** ((l + 1) / (4 * m))) for l in range(layers)]
        permanent = 20 * (p + base * sum(units)) + b
    else:
        at = [m + 2 + l * (cap // (2 * layers)) for l in range(layers + 1)]
        units = [b * p * (1 << l) for l in range(layers)]
        permanent = 20 * (p + base * sum(units)) + b
    assert at[-1] <= cap
    heat = []
    for start in range(0, n, m):
        block = range(start, start + m)
        sizes = [2 * m] * 3 if scalar else [cap] * 3
        if short:
            sizes = [cap - m - 1, 0, 0]
        pools = [
            [f"{role}{start}.{i}" for i in range(size)]
            for role, size in zip("PRT", sizes)
        ]
        heat.append((2, [c(j, side) for j in block for side in range(2)]))
        if mode == "vector":
            heat.extend((1, pool) for pool in pools)
        else:
            heat.append((1, sum(pools, [])))
        for j in block:
            for h in range(r - 1):
                add(rows, permanent, f"S{j}", f"H{h}")
            if short:
                for side in range(2):
                    count = 3 * base if base > 1 else 3 - side
                    add(rows, count * b, f"S{j}", c(j, side))
            else:
                add(rows, 8 * p, f"S{j}", c(j, 0), c(j, 1))
                for k, u in zip(at, units):
                    add(rows, 8 * base * u, f"S{j}", c(j, 0), c(j, 1), *pools[1][:k - 3])
        for l, u in enumerate(units):
            first, end = at[l:l + 2]
            for i, part in product(range(a), range(base)):
                weight = 2 * b if base == 1 else u
                for flip, k in enumerate((first, end)):
                    chosen = [c(j, (part < code[i, j, l]) ^ flip) for j in block]
                    add(rows, weight, f"A{i}", *chosen, *pools[0][:k - m - 1])
            if base == 1:
                continue
            for y, z in product(range(groups), range(p)):
                digit = (z // base**l) % base if mode == "vector" else z
                e = base - 2 * digit - 1
                weight = abs(e) * (u - units[l - 1] if scalar and l else u)
                mirror = mode == "vector" and l < layers - 1
                for flip, k in enumerate((first, end) if mirror else (first,)):
                    chosen = [c(j, (e > 0) ^ flip) for j in block]
                    add(rows, weight, w(y, z), *chosen, *pools[2][:k - m - 1])
    q = max(frequencies(rows).values()) + 1
    for mult, items in heat:
        add(rows, mult * q, *items)
    return rows, at, units


def batches(code, b, r, cap, m, embed):
    """Average two-batch test. The code stores the winning side of each stage."""
    a, n, layers = code.shape
    width = m // 2
    at = [width + 2 + l * (cap // (4 * layers)) for l in range(layers + 1)]
    units = [b << l for l in range(layers + 1)]
    rows, heat = Counter(), []
    for i, j in product(range(a), range(n)):
        third = [w((i + j) % a, 0)] if embed else []
        add(rows, 1, f"A{i}", f"S{j}", *third)
    for start in range(0, n, m):
        block = range(start, start + m)
        lengths = [at[-2] - width - 1, at[-1] - width - 1, at[-2] - 3]
        pools = [
            [f"{role}{start}.{i}" for i in range(size)]
            for role, size in zip("PRT", lengths)
        ]
        heat.append((2, [c(j, side) for j in block for side in range(2)]))
        heat.append((1, sum(pools, [])))
        for i in range(a):
            for part in range(2):
                add(rows, b, f"A{i}", *(c(j, 0) for j in block if j % 2 == part))
            for l in range(layers):
                inc = units[l + 1] - (units[l - 1] if l else 0)
                side = (l + 1) % 2
                for part in range(2):
                    group = [c(j, side) for j in block if code[i, j, l] == (side ^ part)]
                    assert len(group) == width
                    extra = at[l + part] - width - 1
                    add(rows, inc, f"A{i}", *group, *pools[part][:extra])
        for j in block:
            base = [f"S{j}", c(j, 0), c(j, 1)]
            add(rows, 2 * b, *base)
            for l in range(layers):
                add(rows, 2 * units[l], *base, *pools[2][:at[l] - 3])
            for h in range(r - 1):
                add(rows, 4 * units[-1] + b, f"S{j}", f"H{h}")
    q = max(frequencies(rows).values()) + 1
    for mult, items in heat:
        add(rows, mult * q, *items)
    if n == m:
        for i in range(cap - len(frequencies(rows))):
            add(rows, 1, f"X{i}")
        assert len(frequencies(rows)) == cap
    return rows, at, units


def catalogue(a, n, groups, p, r):
    return a + n * 9 + groups * p + r - 1


def verify(code, base, b, r, cap, m, mode, *, embed=False, reverse=False):
    a, n, layers = code.shape
    if mode == "equal":
        rows, q = equal_three(code, base, b, r)
        at, units = [2, 3], [b]
        if (n, b, r) == (6, 1, 1):
            assert (q, sum(rows.values())) == ((31, 520) if base == 1 else (37, 694))
    elif mode == "batches":
        rows, at, units = batches(code, b, r, cap, m, embed)
    else:
        rows, at, units = bounded(code, base, b, r, cap, m, mode, embed)
    ids, grams, bridges, free = rebuild(rows, cap, reverse)
    p = base**layers if mode == "vector" else base
    if mode == "scalar":
        assert len(ids) == catalogue(a, n, ceil(a / p), p, r)
    permanent = {ids[f"H{h}"] for h in range(r - 1)}
    changed, decoded = [], 0
    for i, j, z in product(range(a), range(n), range(p)):
        seeds = {f"A{i}", f"S{j}"}
        if base > 1 or embed:
            seeds.add(w((i + j) % ceil(a / p), z))
        assert frozenset(seeds) in bridges or (
            mode == "equal" and base == 1 and frozenset(seeds | {w((i + j) % a, 0)}) in bridges
        )
        indices = [ids[s] for s in seeds]
        score = grams[:, indices].sum(axis=1)
        score[:, indices] = -1
        ranks = np.argsort(-score, axis=1, kind="stable")
        pair = [ids[c(j, s)] for s in range(2)]
        digits = [(z // base**l) % base if mode == "vector" else z for l in range(layers)]
        original = (base - 2 * digits[-1] - 1) * units[-1] if base > 1 else -b
        if mode == "batches":
            original = (2 * (layers % 2) - 1) * units[-2]
        raw = permanent | {pair[int(original > 0)]}
        for k in range(at[0], cap + 1):
            l = sum(t <= k for t in at) - 1
            full = l == layers
            if full:
                diff = original
            elif mode == "batches":
                side = int(code[i, j, l])
                switched = side == (l + 1) % 2
                diff = (2 * side - 1) * units[max(0, l + switched - 1)]
            elif base == 1:
                diff = (4 * int(code[i, j, 0]) - 3) * b
            else:
                diff = units[l] * (2 * (int(code[i, j, l]) - digits[l]) - 1)
            assert score[k, pair[1]] - score[k, pair[0]] == diff
            selected = set(ranks[k, :r])
            assert set(ranks[k, :r - 1]) == permanent and ranks[k, r - 1] == pair[int(diff > 0)]
            u, v = score[k, ranks[k, r - 1:r + 1]]
            assert u - v == abs(diff) and u - v >= b
            if full:
                assert selected == raw
                continue
            factor = 7 if base == 1 else 8 * base
            if mode == "batches":
                factor = 20
            if mode == "scalar":
                factor = 220 * base * max(1, m / log(len(ids)))
            if mode == "vector":
                factor = 50 * base
            assert (u - v) * factor >= u + v
            changed.append(int(selected != raw))
            answer = int(original > 0) ^ changed[-1]
            for bit in range(max(1, int(log2(base)))):
                cuts = [
                    ((int(x) >> (bit + 1)) << (bit + 1)) + (1 << bit) - 1
                    for x in code[i, j]
                ]
                can_read = digits == cuts if mode == "vector" else digits[l] == cuts[l]
                if can_read:
                    assert answer == (int(code[i, j, l]) >> bit) & 1
                    decoded += 1
    assert decoded == a * n * (at[-1] - at[0]) * max(1, int(log2(base)))
    return free, bytes(changed), decoded


def main():
    # Exhaust all nine independent bits. For these worlds free information
    # agrees exactly when all three column sums agree.
    fibers = {}
    for bits in product(range(2), repeat=9):
        code = np.array(bits).reshape(3, 3, 1)
        free, changes, _ = verify(code, 1, 1, 1, 3, 1, "equal")
        col = tuple(code.sum(axis=0).ravel())
        key, seen = fibers.setdefault(col, (free, set()))
        assert free == key
        seen.add(changes)
    assert len(set(key for key, _ in fibers.values())) == len(fibers) == 64
    assert sum(len(seen) for _, seen in fibers.values()) == 512
    assert max(len(seen) for _, seen in fibers.values()) == 27
    print("exact triples, two inputs: 512 worlds, 64 free classes, largest class 27")

    cases = [
        # mode, cap, m, n, a, layers, base, embed
        ("equal", 3, 1, 6, 6, 1, 1, False),
        ("equal", 3, 1, 6, 6, 1, 2, False),
        ("equal", 3, 1, 12, 12, 1, 4, False),
        ("short", 3, 1, 2, 5, 1, 1, False),
        ("short", 7, 1, 2, 5, 1, 1, True),
        ("short", 3, 1, 2, 5, 1, 2, False),
        ("short", 9, 2, 4, 5, 1, 4, False),
        ("batches", 64, 2, 2, 3, 2, 1, False),
        ("batches", 64, 2, 2, 3, 2, 1, True),
        ("batches", 40, 4, 8, 9, 2, 1, True),
        ("scalar", 18, 2, 4, 5, 2, 4, False),
        ("scalar", 36, 4, 8, 9, 4, 8, False),
        ("vector", 16, 2, 4, 5, 2, 2, False),
        ("vector", 17, 2, 4, 5, 2, 4, False),
        ("vector", 24, 3, 6, 7, 3, 2, False),
    ]
    for mode, cap, m, n, a, layers, base, embed in cases:
        i, j, l = np.indices((a, n, layers))
        code = (i + j * (l + 1) + l + 1) % max(2, base)
        if mode == "batches":
            code = (i + j + l) % 2
        for b, r in [(1, 1), (3, 3)]:
            args = (base, b, r, cap, m, mode)
            for reverse in (False, True):
                one, bits, decoded = verify(code, *args, embed=embed, reverse=reverse)
                second = np.roll(code, 1, axis=0)
                two, other, _ = verify(second, *args, embed=embed, reverse=reverse)
                assert one == two and bits != other
                if mode == "equal" and n == 6:
                    assert sum(x != y for x, y in zip(bits, other)) == 36
        h = 3 if base > 1 or embed else 2
        print(f"{mode} h={h} D={cap} B={base} L={layers}: {decoded} prefix reads per world")


if __name__ == "__main__":
    main()
