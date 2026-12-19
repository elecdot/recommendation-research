"""Independent finite tests of the vector thresholds in second-audit.md.

No project modules, generated files, or external data. Lengths are in creation
order. Duplicate histories are represented by their integer multiplicities.
"""

from collections import defaultdict
from itertools import product

import numpy as np
from scipy.sparse import csr_matrix


def world(x, cap, base, blocks, top, b, seed):
    a, n, levels = x.shape
    m = cap // 8
    assert n == blocks * m <= a and 1 <= levels <= m
    strings = np.array(list(product(range(base), repeat=levels)))
    size = len(strings)
    groups = (a + size - 1) // size
    width = cap // (2 * levels)
    stages = m + 2 + np.arange(levels + 1) * width
    unit = b * size * (1 << np.arange(levels))
    total = base * unit.cumsum()
    assert 8 * width * levels >= 3 * cap and stages[-1] <= cap

    # Shuffle numerical names before constructing the records.
    d = a + 3 * n + groups * size + 3 * blocks * cap + top - 1
    ids = iter(np.random.default_rng(seed).permutation(d))

    def draw(*shape):
        return np.fromiter(ids, dtype=int, count=int(np.prod(shape))).reshape(shape)

    first = draw(a)
    second = draw(n)
    pair = draw(n, 2)
    third = draw(groups, size)
    pad = draw(blocks, 3, cap)
    fixed = draw(top - 1)
    records, multiplicity = [], []

    def put(weight, items, length=None, pool=None):
        row = list(items)
        if length is not None:
            assert 0 <= length - len(row) <= len(pool)
            row.extend(pool[:length - len(row)])
        assert len(set(row)) == len(row) <= cap and weight > 0
        records.append(row)
        multiplicity.append(weight)

    i, j, z = np.indices((a, n, size)).reshape(3, -1)
    queries = np.column_stack((first[i], second[j], third[(i + j) % groups, z]))
    for q in queries:
        put(1, q)
    for block in range(blocks):
        js = np.arange(block * m, (block + 1) * m)
        pa, ps, pw = pad[block]
        for col in js:
            ss = [second[col], *pair[col]]
            put(8 * size, ss)
            for k, u in zip(stages[:-1], unit, strict=True):
                put(8 * base * u, ss, k, ps)
            for h in fixed:
                put(20 * (size + total[-1]) + b, [second[col], h])
        for ell, u in enumerate(unit):
            now, end = stages[ell:ell + 2]
            for row, p in product(range(a), range(base)):
                sides = (x[row, js, ell] > p).astype(int)
                put(u, [first[row], *pair[js, sides]], now, pa)
                put(u, [first[row], *pair[js, 1 - sides]], end, pa)
            for t, vector in enumerate(strings):
                e = base - 1 - 2 * vector[ell]
                for item in third[:, t]:
                    put(abs(e) * u, [item, *pair[js, int(e > 0)]], now, pw)
                    if ell + 1 < levels:
                        put(abs(e) * u, [item, *pair[js, int(e < 0)]], end, pw)

    freq = np.zeros(d, dtype=np.int64)
    for record, weight in zip(records, multiplicity, strict=True):
        freq[record] += weight
    heat = 1 + freq.max()
    for block in range(blocks):
        put(2 * heat, pair[block * m:(block + 1) * m].ravel())
        for pool in pad[block]:
            put(heat, pool)

    # Create the incidence matrix first. Recompute caps by masking its entries
    # using the true row ranks, then do a fresh weighted matrix multiplication.
    length = np.fromiter(map(len, records), dtype=int)
    weight = np.array(multiplicity)
    assert weight.sum() <= d**3 and length.max() == cap
    ix = np.repeat(np.arange(len(length)), length)
    col = np.concatenate(records)
    data = np.ones_like(col)
    incidence = csr_matrix((data, (ix, col)), shape=(len(length), d))
    freq = incidence.T @ weight
    perm = np.lexsort((col, -freq[col], ix))
    ranks = np.empty_like(perm)
    ranks[perm] = np.arange(len(ix)) - np.repeat(length.cumsum() - length, length) + 1
    hist = np.zeros((d, cap + 1), dtype=int)
    np.add.at(hist, (col, ranks), weight[ix])
    gram = (incidence.T @ incidence.multiply(weight[:, None])).toarray()
    assert np.array_equal(hist.sum(axis=1), gram.diagonal())
    inputs = np.r_[first, second, third.ravel()]
    assert freq[pair].min() > freq[pad].max() and freq[pad].min() > freq[inputs].max()
    # Even removal of an entire record can lower a selected score by at most one.
    relevant = incidence[:, np.r_[pair.ravel(), fixed]].getnnz(axis=1) > 0
    assert (incidence[:, inputs].getnnz(axis=1)[relevant] <= 1).all()
    assert gram[np.ix_(first, second)].min() == gram[np.ix_(first, second)].max() == size
    assert gram[np.ix_(third.ravel(), np.r_[first, second])].max() <= size
    # Ordered run-length representation is stronger than comparing length histograms.
    free = tuple(v.tobytes() for v in (gram, hist, length, weight))
    comparison = np.empty((a, n, size, levels, width), dtype=bool)
    ref = strings[z, -1] < base // 2
    row_ix = np.arange(len(queries))
    for k in range(stages[0], cap + 1):
        mask = ranks <= k
        kept = csr_matrix((data[mask], (ix[mask], col[mask])), shape=incidence.shape)
        g = (kept.T @ kept.multiply(weight[:, None])).toarray()
        score = g[queries[:, 0]] + g[queries[:, 1]] + g[queries[:, 2]]
        score[row_ix[:, None], queries] = -1
        left, right = score[row_ix[:, None], pair[j]].T
        if len(fixed):
            assert (score[:, fixed].min(1) >= np.maximum(left, right) + b).all()
        score[:, fixed] = -1
        score[row_ix[:, None], pair[j]] = -1
        assert (score.max(axis=1) < np.minimum(left, right)).all()
        delta = right - left
        if k >= stages[-1]:
            assert np.array_equal(delta, (base - 1 - 2 * strings[z, -1]) * unit[-1])
            assert (abs(delta) >= b).all() and np.array_equal(delta > 0, ref)
        else:
            ell, offset = divmod(k - stages[0], width)
            assert np.array_equal(delta, (2 * (x[i, j, ell] - strings[z, ell]) - 1) * unit[ell])
            assert (50 * base * abs(delta) >= left + right).all()
            comparison[i, j, z, ell, offset] = (delta > 0) ^ ref
    # Reconstruct digits solely from the previously decoded prefix and change flags.
    prefix = np.zeros_like(x)
    for step in range(base.bit_length() - 2, -1, -1):
        cuts = prefix + (1 << step) - 1
        address = cuts @ (base ** np.arange(levels - 1, -1, -1))
        changed = comparison[np.arange(a)[:, None], np.arange(n), address]
        assert (changed == changed[:, :, :, :1]).all()
        decoded = changed[:, :, :, 0] ^ (cuts[:, :, -1:] < base // 2)
        prefix += decoded.astype(int) << step
    assert np.array_equal(x, prefix)
    return free, comparison.tobytes(), int(weight.sum()), d


def main():
    buckets = defaultdict(set)
    for word in product(range(2), repeat=8):
        x = np.array(word).reshape(2, 2, 2)
        key, response, users, d = world(x, 16, 2, 1, 1, 1, 20261219)
        buckets[key].add(response)
    assert sum(map(len, buckets.values())) == 256
    assert len(buckets) == 100 and max(map(len, buckets.values())) == 4
    print(f"256 worlds: d={d}, users={users}, free classes={len(buckets)}, "
          f"largest={max(map(len, buckets.values()))}")
    rng = np.random.default_rng(20261219)
    # Forced small parameters, including non-divisible groups and unfinished tails.
    for cap, base, levels, blocks, a, top, b in [
        (8, 4, 1, 2, 5, 4, 1),
        (15, 8, 1, 3, 9, 1, 3),
        (19, 4, 2, 2, 17, 3, 2),
        (25, 2, 3, 2, 10, 4, 3),
        (33, 2, 2, 2, 13, 2, 4),
    ]:
        x = rng.integers(base, size=(a, blocks * (cap // 8), levels))
        y = x.copy()
        # Independent permutations by block and level retain all public statistics.
        for piece in np.split(y, blocks, axis=1):
            for ell in range(levels):
                rng.shuffle(piece[:, :, ell], axis=0)
        args = (cap, base, blocks, top, b, int(rng.integers(1 << 32)))
        key, response, users, d = world(x, *args)
        key2, response2, _, _ = world(y, *args)
        assert key == key2 and response != response2
        print(f"D={cap}, B={base}, L={levels}, d={d}, users={users}, "
              f"queries={a * x.shape[1] * base**levels}")


if __name__ == "__main__":
    main()
