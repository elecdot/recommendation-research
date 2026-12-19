"""Deterministic, synthetic checks of the two table experiments.

Mass, count and distance arithmetic is integral or rational. Only the
parity error probabilities and the resulting Hoeffding bound use floats.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, exp, factorial, log, prod


def table(rows):
    cols = list(zip(*rows, strict=True))
    return tuple(map(sum, cols)) + tuple(
        sum(a * b for a, b in zip(x, y, strict=True)) for x, y in combinations(cols, 2)
    )


def collisions():
    """Use two active blocks with genuinely ambiguous local count tables."""
    # L=5, Z=X4=X5=1. The local singles force all three constants.
    local = [((1, -1) + x + (1, 1)) for x in product((-1, 1), repeat=3)]
    choices = list(combinations_with_replacement(local, 5))
    candidates = []
    for s in (-1, 1):
        target = table([x for x in local if prod(x[2:]) == s] + [local[0 if s < 0 else 7]])
        solutions = [rows for rows in choices if table(rows) == target]
        assert len(solutions) == 2
        candidates.append(solutions)
    # Ten activations among ten rows leave no room for inactive events.
    # Per-block mixture probabilities and common denominators cancel.
    likelihoods = Counter()
    tables = set()
    for left, right in product(*candidates):
        rows = [x + (1,) * 8 for x in left] + [(1,) * 7 + x + (1,) for x in right]
        tables.add(table(rows))
        mult = factorial(10) // prod(factorial(a) for a in Counter(rows).values())
        for u, v in product((-1, 1), repeat=2):
            likelihoods[u, v] += mult * prod(
                2 + sign * prod(x[2:]) for group, sign in ((left, u), (right, v)) for x in group
            )
    assert len(tables) == 1
    assert likelihoods[-1, -1] * likelihoods[1, 1] == likelihoods[-1, 1] * likelihoods[1, -1]
    means = [
        Fraction(sum(k[i] * w for k, w in likelihoods.items()), likelihoods.total())
        for i in range(2)
    ]
    assert means == [Fraction(-43, 206), Fraction(43, 206)]
    print(f"collisions: {len(choices)} local multisets per block, 4 joint preimages, "
          f"1 full table, posterior means {means[0]}, {means[1]}")


def hidden_list():
    """One table with four groups of repeated columns and a separate private sample."""
    n, copies, eps = 4096, 512, Fraction(1, 16)
    m = 4 * copies
    words = [x + (1,) for x in product((-1, 1), repeat=3)]
    # All single and pair marginals of the first three bits are uniform.
    # Walsh inversion leaves only the third coefficient. Integral counts
    # range from 0 through n/4 on each of the four positive parity words.
    def empirical(j):
        return tuple(j if prod(x) == 1 else n // 4 - j for x in words)

    true = empirical(368)
    released = empirical(369)
    private = list(true)
    private[-1] -= 1
    private[3] += 1
    assert all(c > 0 for c in true)
    assert private != list(released) and private != list(true)
    assert sum(x[0] * w for x, w in zip(words, private, strict=True)) == -2
    # Count every unordered triple without allocating the full catalog.
    types = []
    for cols in combinations_with_replacement(range(4), 3):
        freq = prod(comb(copies, h) for h in Counter(cols).values())
        codes = [sum((x[i] == 1) << k for k, i in enumerate(cols)) for x in words]
        types.append((freq, codes))
    length = comb(m, 3)
    assert sum(f for f, _ in types) == length
    den = 1_280_001
    assert den >= 10_000 * 8 / eps and den % n

    def distance(a, b):
        exact = rounded = 0
        for f, codes in types:
            aa, bb = [0] * 8, [0] * 8
            for k, val in enumerate(codes):
                aa[val] += a[k]
                bb[val] += b[k]
            for v, w in zip(aa, bb, strict=True):
                exact += f * abs(v - w)
                rounded += f * abs(v * den // n - w * den // n)
        return Fraction(exact, n * length), Fraction(rounded, den * length)

    assert max(distance(true, law)[0] for law in (private, released)) <= eps / 100
    assert distance(private, released)[0] <= eps / 40
    close, far, errors = [], [], []
    for j in range(n // 4 + 1):
        exact, rounded = distance(private, empirical(j))
        errors.append(abs(exact - rounded))
        prob = (1 - exp(-rounded / eps)) / 2
        if exact <= eps / 40:
            close.append(prob)
        if exact >= eps / 8:
            far.append(prob)
    assert 0 < max(errors) <= eps / 5000
    gap = min(far) - max(close)
    assert gap > 0
    bits = ceil(2 * log(4 * len(errors) / eps) / gap**2)
    assert len(errors) * exp(-bits * gap**2 / 2) <= eps / 4
    print(f"list: {length} subsets, {len(errors)} laws, {len(close)} near, {len(far)} far, "
          f"max rounding error {float(max(errors)):.8g}, parity gap {gap:.8f}, "
          f"{bits} sufficient bits")


if __name__ == "__main__":
    collisions()
    hidden_list()
