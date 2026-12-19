"""Small independent checks of the count law and its constructive estimator."""

from collections import Counter
from itertools import combinations, product
from math import ceil
import unittest

import numpy as np
from numpy.testing import assert_allclose

from tables import Design, covers, masks, subsets


def partitions(items):
    """Reference implementation of *all* set partitions, in no special order."""
    if not items:
        yield []
        return
    head = items[0]
    for parts in partitions(items[1:]):
        yield [(head,), *parts]
        for i in range(len(parts)):
            yield [*parts[:i], (*parts[i], head), *parts[i + 1:]]


def reference(design, counts, cover):
    """Tiny explicit tensor enumeration, independent of the sparse recurrence."""
    kappa = {}
    for length in range(1, len(cover) + 1):
        for seq in combinations(cover, length):
            numer = denom = 0.0
            for ix in product(*(range(len(counts[m])) for m in seq)):
                keys = dict(zip(seq, ix, strict=True))
                size = {}
                sets = {}
                for m in seq:
                    col = np.repeat(design.cells[m], design.sizes)
                    sets[m] = set(np.flatnonzero(col == keys[m]))
                    size[m] = len(sets[m])

                def overlap(ms):
                    return len(set.intersection(*(sets[m] for m in ms)))

                v = overlap(seq)
                if not v:
                    continue
                factor = 1.0 / np.prod([size[m] for m in seq])
                result = 0.0
                # Expand the product after subtracting the lower cumulants
                # in the exponent, using the *unscaled* integer counts.
                for r in range(len(seq) + 1):
                    for chosen in combinations(seq, r):
                        for parts in partitions(chosen):
                            if len(parts) == 1 and r == len(seq):
                                continue
                            term = np.prod([counts[m][keys[m]] for m in seq if m not in chosen])
                            for part in parts:
                                term = term * (-kappa[frozenset(part)] * overlap(part))
                            result += term
                numer += factor * result * v
                denom += factor * v * v
            kappa[frozenset(seq)] = numer / denom
    return sum(np.prod([kappa[frozenset(x)] for x in p]) for p in partitions(cover))


class Check(unittest.TestCase):
    def test_crossing_cells(self):
        # Two incompatible coarsenings with a common finest scale.
        sizes = np.array([3, 4, 5, 6, 1, 2])
        d = Design(sizes, {
            **{1 << i: np.arange(6) for i in range(5)},
            3: np.array([0, 0, 0, 1, 1, 1]),
            6: np.array([0, 1, 2, 0, 1, 2]),
            24: np.array([0, 0, 1, 1, 2, 2]),
        })
        rng = np.random.default_rng(3107)
        x = rng.integers(0, 2, size=(sizes.sum(), 5))
        counts = d.release(x)
        for cover in covers(31, d.cells):
            full = np.array([np.repeat(d.cells[m], sizes) for m in cover])
            counts2 = Counter(map(tuple, full.T))
            sizes2 = [Counter(col) for col in full]
            raw = sum(n**2 / np.prod([m[c] for c, m in zip(ix, sizes2, strict=True)])
                      for ix, n in counts2.items())
            assert_allclose(d.weight(cover), raw)
            assert_allclose(d.estimate(counts, cover, clip=False),
                            reference(d, counts, cover), atol=1e-10)

    def test_minimal_enumeration(self):
        available = tuple(masks(4, 3))
        for t in subsets(15):
            candidates = [s for s in available if s | t == t]
            result = set()
            for size in range(1, 5):
                for a in combinations(sorted(candidates), size):
                    if np.bitwise_or.reduce(a) == t and not any(
                        set(b) < set(a) for b in result
                    ):
                        result.add(a)
            self.assertEqual(set(covers(t, available)), result)

    def test_tag_law(self):
        for sizes in [[5], [1, 1, 1], [1, 33, 5], [12, 15, 17], [5] * 10]:
            for k in range(2, 7):
                d = Design.multiscale(sizes, k)
                w = d.weight(d.best((1 << k) - 1))
                assert_allclose(w, max(sum(sizes)**(2 - ceil(k / 2)),
                                       sum(n**(2-k) for n in sizes)))

    def test_mixed_gain(self):
        d = Design.multiscale([9, 9, 9], 7, local=2, pooled=3)
        # A pair, a pair, and a triple have a greater weight than
        # two triples plus a singleton, or four local pairs.
        assert_allclose(d.weight((3, 12, 112)), 1/9)
        assert_allclose(d.weight((7, 56, 64)), 1/27)
        assert_allclose(d.weight((3, 12, 48, 96)), 1/27)

    def test_full_rows(self):
        d = Design.multiscale([1] * 16, 5)
        rng = np.random.default_rng(39)
        for _ in range(6):
            x = rng.integers(0, 2, size=(16, 5))
            counts = d.release(x)
            for t in subsets(31):
                seq = tuple(1 << i for i in range(5) if t >> i & 1)
                y = np.mean(np.all(x[:, [i for i in range(5) if t >> i & 1]], axis=1))
                assert_allclose(d.estimate(counts, seq, clip=False), y, atol=1e-12)

    def test_pooled_covariance(self):
        sizes = [3] * 8
        d = Design.multiscale(sizes, 3, local=2)
        x = np.random.default_rng(22).integers(0, 2, size=(24, 3))
        c = d.release(x)
        expected = np.cov(c[3], c[4], bias=True)[0, 1] / 3 + c[3].mean()*c[4].mean()/9
        assert_allclose(d.estimate(c, (3, 4), clip=False), expected)
        assert_allclose(d.estimate(c, (1,)), x[:, 0].mean())

    def test_boundary_parity(self):
        # Same population pairs, but the pooled diagonal alone separates
        # the two boundary models when the number of rows is odd.
        space = np.asarray(list(product([0, 1], repeat=5)))
        for sign in (-1, 1):
            x = space[np.prod(2*space-1, axis=1) == sign]
            assert_allclose(x.T @ x, 4*(1+np.eye(5)))
            c = Design.multiscale([15], 5).release(x[:15])
            self.assertEqual((-1)**sum(15 - int(c[1<<i][0]) for i in range(5)), sign)


if __name__ == "__main__":
    unittest.main()
