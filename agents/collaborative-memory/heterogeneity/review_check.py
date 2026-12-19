"""Independent finite checks for the heterogeneous-market review.

Run from the repository root with the locked uv project. No empirical data,
estimation, simulation, or imports from the paper's implementation are used.
All checks use integers and rationals. Only printed variance ratios are rounded.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


ROWS = tuple(product((-1, 1), repeat=3))
SIGNS = tuple(map(prod, ROWS))
PSI = tuple(x + tuple(prod(x) * y for y in x) for x in ROWS)
CLASSES = {s: tuple(i for i, f in enumerate(SIGNS) if f == s) for s in (1, -1)}


def table(rows):
    return tuple(map(sum, zip(*(PSI[i] for i in rows))))


def elementary(values, j):
    return sum(map(prod, combinations(values, j)))


def correction(rows):
    """Normalized homogeneous coefficients of P_+ minus P_- in the review."""
    signs = {SIGNS[i] for i in rows}
    if len(signs) != 1:
        return 0
    c = tuple(Counter(rows).values())
    return signs.pop() * (
        -1
        + Fraction(8 * elementary(c, 2), 12)
        - 3 * elementary(c, 3)
        + Fraction(896 * elementary(c, 4), 24)
    )


def check_exact_radius():
    """An alias and a matching decoder, using only the n=4 table law."""
    radius = Fraction(3, 85)
    by_table = defaultdict(set)
    histogram_count = 0
    for rows in combinations_with_replacement(range(8), 4):
        histogram_count += 1
        score = Fraction(sum(SIGNS[i] for i in rows), 4)
        by_table[table(rows)].add(score - radius * correction(rows))
    assert (histogram_count, len(by_table)) == (330, 329)
    assert all(len(scores) == 1 for scores in by_table.values())
    decoder = {y: next(iter(scores)) for y, scores in by_table.items()}
    assert decoder[(0,) * 6] == 0

    masses = {1: Counter(), -1: Counter()}
    target = Counter()
    trace = Counter()
    components = []
    for parity, indices in CLASSES.items():
        for size in range(1, 5):
            for subset in combinations(indices, size):
                # Uniform sampling from the specified subset of a parity class.
                law = Counter(table(sample) for sample in product(subset, repeat=4))
                assert law.total() == size**4
                side = parity * (-1) ** (4 - size)
                masses[side].update(law)
                target[side] += parity * size**4
                trace[side] += size**2 * sum(t * t for t in table(subset))
                components.append((subset, parity, law))
                integral = sum(decoder[y] * w for y, w in law.items())
                assert parity - integral / size**4 == side * radius
    assert masses[1] == masses[-1]
    for side in (1, -1):
        mass = masses[side]
        assert mass.total() == 680
        assert Fraction(target[side], mass.total()) == side * radius
        assert Fraction(trace[side], mass.total()) == Fraction(54, 85)
        for i in range(6):
            assert sum(y[i] * w for y, w in mass.items()) == 0
    print("n=4  histograms 330  tables 329  common-law cells", len(masses[1]))
    print("prior mass 680  targets +/-3/85  trace 54/85  sharp exact-law radius 3/85")
    return components


def check_conditional(components):
    """Check the proposed adaptive estimator at each ordered latent pair."""
    for (a, sa, la), (b, sb, lb) in product(components, repeat=2):
        # y,z are sums. Both statistics below use 12 * 4^2 as denominator.
        u = v = 0
        for (y, wy), (z, wz) in product(la.items(), lb.items()):
            d = tuple(i - j for i, j in zip(y, z))
            u += 2 * wy * wz * sum(
                y[i] * z[i + 3] + z[i] * y[i + 3] + 4 * d[i] * d[i + 3]
                for i in range(3)
            )
            v += wy * wz * (
                sum(2 * i * j + 4 * (i - j) ** 2 for i, j in zip(y, z)) - 12 * 4**2
            )
        delta = tuple(
            Fraction(i, len(a)) - Fraction(j, len(b)) for i, j in zip(table(a), table(b))
        )
        bias = sum(delta[i] * delta[i + 3] for i in range(3)) / 2
        budget = sum(t**2 for t in delta) / 4
        denom = 12 * 4**2 * la.total() * lb.total()
        assert Fraction(u, denom) == Fraction(sa + sb, 2) + bias
        assert Fraction(v, denom) == budget >= abs(bias)
    print("conditional U,V identities and bias bound  latent pairs", len(components) ** 2)


def check_local_symbol():
    """Check the first two orders of the frozen directional derivatives."""
    z = tuple(Fraction(k, 20) for k in (1, -4, -3, 2, 0, 5))
    theta = Fraction(-1, 3)
    for root_n in (2, 3, 11):
        n = root_n**2
        assert sum(map(abs, z)) / root_n + abs(theta) < 1
        vectors = [
            tuple(root_n * y - center for y, center in zip(psi, z)) + (s - theta,)
            for psi, s in zip(PSI, SIGNS)
        ]
        for i in range(7):
            assert sum(s * d[i] for s, d in zip(SIGNS, vectors)) == 8 * (i == 6)
            for j in range(7):
                # This numerator corresponds to the coefficient times 16(n-1).
                value = sum(
                    s * (vectors[a][i] * vectors[b][j] + vectors[a][j] * vectors[b][i])
                    for s, indices in CLASSES.items()
                    for a, b in combinations(indices, 2)
                )
                if i == j == 6:
                    expected = -48 * theta
                elif 6 in (i, j):
                    expected = -24 * z[min(i, j)]
                else:
                    expected = -8 * n * (abs(i - j) == 3)
                assert value == expected
    print("local second-order symbol  n=4,9,121  all 49 entries")


def check_singletons():
    """A finite obstruction to extending the h=0 conclusion to degree four."""
    rows = tuple(product((-1, 1), repeat=4))
    mixture = {}
    for side in (-1, 1):
        mixture[side] = Counter()
        for flip in (-1, 1):
            weights = {}
            for x in rows:
                a, b = prod(x[:2]), prod(x[2:])
                weights[x] = 9 + 3 * flip * (a - side * b) + side * a * b
            assert min(weights.values()) > 0
            assert sum(weights.values()) == 144
            assert sum(weights[x] * prod(x) for x in rows) == 16 * side
            for i in range(4):
                assert sum(weights[x] * x[i] for x in rows) == 0
            for x, y in product(rows, repeat=2):
                totals = tuple(i + j for i, j in zip(x, y))
                mixture[side][totals] += weights[x] * weights[y]
    assert mixture[1] == mixture[-1]
    print("four singleton sums  n=2  common-law cells", len(mixture[1]), " h=0  targets +/-1/9")


def mean_moments(support, weights, count, order):
    """Recover moments of an iid sample mean by adding one draw at a time."""
    row_sums = [
        sum(w * x**k for x, w in zip(support, weights)) for k in range(order + 1)
    ]
    values = [1] + [0] * order
    for _ in range(count):
        values = [
            sum(comb(k, j) * values[j] * row_sums[k - j] for j in range(k + 1))
            for k in range(order + 1)
        ]
    return [Fraction(value, count**k * row_sums[0] ** count) for k, value in enumerate(values)]


def lagrange(n, arm, nodes):
    x = Fraction(1, n * arm)
    return prod(
        (1 - y) / (x - y)
        for i in range(1, nodes + 1)
        if i != arm
        for y in [Fraction(1, n * i)]
    )


def linked_polynomial(n, arm, m):
    """Coefficients of A^i B^(m-i) on this arm after separate extrapolations."""
    coeff = [Fraction(arm == 1)] + [Fraction(0)] * m
    for size in range(arm, m + 1):
        w = comb(m, size) * lagrange(n, arm, size)
        for i in range(size + 1):
            coeff[i] += w * comb(size, i) * (-1) ** (size - i)
    return coeff


def check_two_batches():
    """Use three different laws on the same five-point scalar feature."""
    support = (-2, 0, 1, 3, 5)
    markets = ((1, 1, 1, 1, 1), (8, 2, 3, 1, 1), (1, 2, 2, 3, 4))
    for m, n in product((3, 4), (4, 16, 64)):
        pooled, linked = 0, 0
        means = [0] * len(markets)
        raw_means = [0] * len(markets)
        for arm in range(1, m + 1):
            w = lagrange(n, arm, m)
            c = linked_polynomial(n, arm, m)
            first, second = 0, 0
            raw_first, raw_second = 0, 0
            for k, weights in enumerate(markets):
                a = mean_moments(support, weights, arm * n, 2 * m)
                b = mean_moments(support, weights, n, 2 * m)
                value = sum(c[i] * a[i] * b[m - i] for i in range(m + 1))
                means[k] += value
                first += value
                second += sum(
                    c[i] * c[j] * a[i + j] * b[2 * m - i - j]
                    for i, j in product(range(m + 1), repeat=2)
                )
                raw_means[k] += w * a[m]
                raw_first += w * a[m]
                raw_second += w**2 * a[2 * m]
            kappa = len(markets)
            pooled += raw_second / kappa - (raw_first / kappa) ** 2
            linked += second / kappa - (first / kappa) ** 2
        truth = [mean_moments(support, w, 1, m)[m] for w in markets]
        assert means == raw_means == truth
        print(
            f"m={m} n={n:2d}  unlinked variance/n^(2m-2) {float(pooled / n**(2*m-2)):.6f}"
            f"  linked variance/n^(m-2) {float(linked / n**(m-2)):.6f}"
        )


if __name__ == "__main__":
    check_conditional(check_exact_radius())
    check_local_symbol()
    check_singletons()
    check_two_batches()
