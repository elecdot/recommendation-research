"""Small exhaustive arithmetic checks for the convexification review.

All data are synthetic.  Each histogram mass is scaled by four to make
x = -2, -3/2, ..., 2 correspond to integer weights.
"""
from itertools import combinations, product
from math import comb, log2

import numpy as np


AB = tuple(product((0, 1), repeat=2))


def local():
    rows = np.array([(a, b, 1 - d, d) for a, b in AB for d in (0, 1)], dtype=np.int64)
    gram = np.array([[6, 3, 2, 4], [3, 5, 2, 3], [2, 2, 4, 0], [4, 3, 0, 6]])
    # Complementarity follows because C and D have disjoint supports
    # and their counts sum to 10. Enumerate every histogram on 8 row types.
    survivors = []
    for cuts in combinations(range(17), 7):
        w = np.diff((-1,) + cuts + (17,)) - 1
        assert w.min() >= 0 and w.sum() == 10
        if np.array_equal((rows.T * w) @ rows, gram):
            survivors.append(w)
    assert len(survivors) == 3
    survivors.sort(key=lambda w: w[1])
    assert np.array_equal(survivors[1] * 2, survivors[0] + survivors[2])
    # z = 2x in {-4,...,4} and t = 1 + z/4. Four units per count.
    weights = np.array([(4 - j) * survivors[0] + j * survivors[1] for j in range(9)])
    for z, w in zip(range(-4, 5), weights, strict=True):
        assert (w >= 0).all() and w.sum() == 40
        assert np.array_equal((rows.T * w) @ rows, 4 * gram)
        assert np.array_equal(w[1::2] - w[::2], [2 * z, -2 * z, 4 - 2 * z, 4 + 2 * z])
    return rows, weights


def binary_code(r):
    words = []
    distance = (r + 4) // 5
    for word in product((0, 1), repeat=2*r):
        if all(sum(x != y for x, y in zip(word, old, strict=True)) >= distance for old in words):
            words.append(word)
            if len(words) == 2**r:
                break
    assert len(words) == 2**r
    return np.array(words, dtype=np.int64)


def build(r, expanded):
    """Return distinct marked rows, their scaled masses, and query metadata."""
    raw, counts = local()
    states = np.array(list(product(range(-4, 5), repeat=r)), dtype=int)
    blocks = []
    weights = []
    q = 1 << r
    if expanded:
        words = binary_code(r)
        dirs = np.array(list(product((0, 1), repeat=r)), dtype=int)
        size = 3*q
    else:
        size = 4*r
    for h in range(r):
        rows = np.zeros((8, size), dtype=np.int64)
        if expanded:
            rows[:, :q] = raw[:, 2 + dirs[:, h]]
            rows[:, q:2*q] = raw[:, 0:1]
            rows[:, 2*q:] = raw[:, 1:2]
        else:
            rows[:, 4*h:4*h+4] = raw
        blocks.append(rows)
        weights.append(counts[states[:, h] + 4])
        grams = (rows.T * weights[-1][0]) @ rows
        for w in counts:
            assert np.array_equal((rows.T * w) @ rows, grams)
    if expanded:
        for p in range(2*r):
            for u, v in AB:
                row = np.concatenate([np.ones(q, dtype=np.int64), words[:, p] ^ u, words[:, p] ^ v])
                blocks.append(row[None, :])
                weights.append(np.full((len(states), 1), 40, dtype=np.int64))
    assert len(blocks) == (9*r if expanded else r)
    return np.vstack(blocks), np.hstack(weights), states


def exhaustive(r, expanded):
    rows, weights, states = build(r, expanded)
    q = 1 << r
    j = rows.shape[1]
    integer = np.all(states % 4 == 0, axis=1)
    strict = np.all(states % 2 == 1, axis=1)
    vertices = np.all(abs(states) == 4, axis=1)
    assert (integer.sum(), strict.sum(), vertices.sum()) == (3**r, 4**r, 2**r)
    assert np.all(weights.sum(axis=1) == (9 if expanded else 1)*r*40)
    losses = np.zeros(len(states), dtype=np.int64)
    prior_loss = 0
    masks = []
    conflict = []
    for a, b in combinations(range(j), 2):
        if expanded:
            ab = q <= a < 2*q <= b
        else:
            ab = a % 4 == 0 and b == a + 1
        for u, v in AB:
            keep = ((rows[:, a] == u) & (rows[:, b] == v))
            scores = weights @ (rows * keep[:, None])
            scores[:, [a, b]] = -1
            best = scores.max(axis=1)
            canonical = scores.argmax(axis=1)
            masks.append(canonical)
            assert np.ptp(weights @ keep) == 0
            # Check an optimum against the uniform prior on the extreme files.
            prior_loss += best[vertices].sum() - scores[vertices].sum(axis=0).max()
            if ab and (expanded or (u, v) != (0, 0)):
                assert np.all((scores[strict] == best[strict, None]).sum(axis=1) == 1)
                conflict.append(canonical)
                if expanded:
                    assert np.all(best - scores[:, q:].max(axis=1) >= 2*r)
                    action = 0 if not u else q - 1  # C,C,D,D
                else:
                    action = a + (3 if u else 2)  # -,C,D,D
            else:
                free = np.flatnonzero((scores == best[:, None]).all(axis=0))
                assert free.size
                action = free[0]
            losses += best - scores[:, action]
    maps = np.column_stack(masks)
    patterns = np.column_stack(conflict)
    assert len(np.unique(patterns[integer], axis=0)) == 3**r
    assert len(np.unique(patterns[strict], axis=0)) == 4**r
    # The two strictly decided integer test cells 10 and 11 per block distinguish t.
    stride = 4 if expanded else 3
    pair_labels = np.array([k % stride >= stride - 2 for k in range(patterns.shape[1])])
    assert len(np.unique(patterns[integer][:, pair_labels], axis=0)) == 3**r
    assert len(np.unique(maps[integer], axis=0)) == 3**r
    if expanded:
        assert losses.max() == 4 * 3 * r * q*q
        assert prior_loss == 4 * 3 * r * q*q * vertices.sum()
        assert len(np.unique(maps, axis=0)) == 5**r
        # Every boundary can use the open region to its right, except x=2.
        right = np.where(states % 2 != 0, states, np.minimum(3, states + 1))
        ix = np.ravel_multi_index((right+4).T, (9,)*r)
        chosen = maps[ix]
        # Recheck all chosen actions directly on each boundary including
        # mixed pairs, rather than assuming the non-AB maps are invariant.
        k = 0
        for a,b in combinations(range(j), 2):
            for u,v in AB:
                match = (rows[:, a] == u) & (rows[:, b] == v)
                scores = weights @ (rows * match[:, None])
                scores[:, [a, b]] = -1
                assert np.all(scores[np.arange(len(states)), chosen[:,k]] == scores.max(axis=1))
                k += 1
    else:
        assert prior_loss == 4 * 2 * r * vertices.sum()
        assert losses.max() == 4 * 3 * r
    print("expanded" if expanded else "original", r, "grid", len(states),
          "inputs", maps.shape[1], "integer messages", 3**r,
          "strict hull messages", 4**r, "hull canonical maps on grid", len(np.unique(maps,axis=0)),
          "deterministic", losses.max()/4, "endpoint prior", prior_loss/vertices.sum()/4)


def entropy():
    def h(x):
        return -x*log2(x)-(1-x)*log2(1-x)
    lo, hi = 0., .75
    for _ in range(55):
        x = (lo + hi) / 2
        if h(x) + x*log2(3) < 2-log2(3):
            lo = x
        else:
            hi = x
    assert abs(x - .05865) < 5e-6
    assert 2*(1-h(.1)) > 1
    for r in range(2, 201):
        d = (r + 4)//5
        assert sum(comb(2*r,k) for k in range(d))*2**r < (1 << (2*r))
    print("delta", x, "delta/810", x/810)


if __name__ == "__main__":
    for expanded in (False, True):
        for r in (2, 3):
            exhaustive(r, expanded)
    entropy()
