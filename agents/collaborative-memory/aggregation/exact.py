"""Exact Bayes comparisons from the entire count experiment.

Parity laws of strength ±1/2, equal priors. No sampling, priors over
learners or fitted parameters. All pushed-forward masses are integers
until the final reported probabilities. Counts are packed as digits in
base n+1 with unbounded integer precision.
"""

import argparse
import csv
import itertools
from math import comb, prod, sqrt
from pathlib import Path

import numpy as np

from tables import Design


def row_step(d, g, design):
    n = int(sum(design.sizes))
    shift = 0
    codes = []
    for s, col in design.cells.items():
        codes.append((s, (n + 1) ** (shift + int(col[g]))))
        shift += int(max(col)) + 1
    for x in range(1 << d):
        sign = (-1) ** (d - x.bit_count())
        yield sum(z for s, z in codes if s & x == s), 2 + sign, 2 - sign, sign


def law(d, design):
    # Each value has two weighted masses and the first two coefficients
    # at theta=0 of the polynomial product of (1 + sign*theta).
    current = {0: (1, 1, 1, 0)}
    for g, size in enumerate(design.sizes):
        steps = tuple(row_step(d, g, design))
        for _ in range(int(size)):
            next_law = {}
            for val, (p, q, r, a) in current.items():
                for inc, wp, wq, sign in steps:
                    new = val + inc
                    u, v, w, z = next_law.get(new, (0, 0, 0, 0))
                    next_law[new] = u + p*wp, v + q*wq, w + r, z + a + r*sign
            current = next_law
    return current


def stats(d, design):
    k = (1 << d) - 1
    n = int(sum(design.sizes))
    w = design.weight(design.best(k))
    observed = law(d, design)
    total = 2 ** ((d+1)*n)
    assert sum(a for a, _, _, _ in observed.values()) == total
    assert sum(b for _, b, _, _ in observed.values()) == total
    assert sum(r for _, _, r, _ in observed.values()) == 2 ** (d*n)
    assert sum(s for _, _, _, s in observed.values()) == 0
    gap = sum(abs(a-b) for a, b, _, _ in observed.values())
    best = 0.5 + gap / (4 * total)
    fisher = sum(s*s/r for _, _, r, s in observed.values()) / 2**(d*n)
    h2 = sum((sqrt(a)-sqrt(b))**2 for a, b, _, _ in observed.values())/total
    # Sign accuracy maps exactly to predicting the kth choice.
    ans = dict(k=d, n=n, groups=len(design.sizes), counts=len(observed),
               weight=w, fisher=fisher, hellinger2=h2,
               sign_accuracy=best, new_user_hit=0.5 + 0.5*(best-0.5))
    best_full = sum(comb(n, i)*max(3**i, 3**(n-i)) for i in range(n+1))/(2*4**n)
    assert best <= best_full + 1e-12
    ans["raw_sign_accuracy"] = best_full
    return ans


def independent_check():
    # Verify the polynomial convolution against explicit row-wise release,
    # including an asymmetric group layout.
    for sizes in ([1, 1, 1], [2, 1], [3], [2, 2]):
        n = sum(sizes)
        d = 3
        design = Design.multiscale(sizes, d)
        gold = {}
        for binary in itertools.product([0, 1], repeat=n*d):
            rows = np.array(binary).reshape(n, d)
            signs = np.prod(2*rows-1, axis=1)
            key = 0
            for val in reversed(np.concatenate(list(design.release(rows).values()))):
                key = (n+1)*key + int(val)
            u, v, w, z = gold.get(key, (0, 0, 0, 0))
            gold[key] = (u + prod(2+signs), v + prod(2-signs), w+1, z+sum(signs))
        assert law(d, design) == gold
    # With separate column counts in each group, the score at zero is
    # the product of the sign sums divided by the group size to power d-1.
    for d in (3, 4, 5):
        for sizes in ([3], [2, 3], [1, 2, 1]):
            data = stats(d, Design.multiscale(sizes, d, pooled=1))
            assert abs(data["fisher"]-sum(b**(2-d) for b in sizes)) < 1e-9


def exact_cases():
    for k, max_n in ((3, 15), (4, 6), (5, 4)):
        for n in range(1, max_n+1):
            yield stats(k, Design.multiscale([n], k))
    for d, groups in ((3, [2, 2]), (3, [3, 3]), (3, [2, 2, 2]),
                      (3, [4, 4]), (4, [2, 2]), (5, [2, 2])):
        yield stats(d, Design.multiscale(groups, d))


def write_csv(path, data):
    with path.open("w", newline="") as f:
        first = next(data)
        writer = csv.DictWriter(f, first, lineterminator="\n")
        writer.writeheader()
        for row in itertools.chain([first], data):
            writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v
                             for k, v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("exact.csv"))
    opt = parser.parse_args()
    independent_check()
    write_csv(opt.output, exact_cases())
