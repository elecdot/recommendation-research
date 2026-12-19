"""Independent exact finite checks for the two decision manuscripts."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import factorial, prod


def aggregate_prior(mixture, n):
    """Return the sum law, row second moment and scaled mean variance."""
    mass = Counter()
    second = variance = 0
    assert sum(mixture.values()) == 54
    for triple, weight in mixture.items():
        assert sum(triple) == 7 and min(triple) > 0
        for left, middle, right in (triple, triple[::-1]):
            q = Q(weight, 108)
            second += q * Q(left + right, 7)
            # Each triple and its reflection have the same mass.
            variance += q * (n - 1) * Q(right - left, 7) ** 2
            law = {0: q}
            for _ in range(n):
                new = Counter()
                for x, count in zip((-1, 0, 1), (left, middle, right)):
                    for total, prob in law.items():
                        new[total + x] += prob * Q(count, 7)
                law = new
            mass.update(law)
    assert sum(mass.values()) == 1
    return mass, second, variance


def check_adaptation():
    first = {(2, 2, 3): 2, (1, 4, 2): 39, (1, 3, 3): 13}
    second = {(2, 3, 2): 52, (1, 5, 1): 1, (1, 2, 4): 1}
    law_a, r_a, c_a = aggregate_prior(first, 4)
    law_b, r_b, c_b = aggregate_prior(second, 4)
    assert law_a == law_b and r_a + c_a == r_b + c_b
    assert r_b - r_a == Q(2, 21) > (c_a + c_b) / 2
    assert aggregate_prior(first, 5)[0] != aggregate_prior(second, 5)[0]
    # Two independent axes create four alternatives at a single table law.
    options = ((law_a, r_a, c_a), (law_b, r_b, c_b))
    joint = set()
    targets = set()
    for (x, rx, cx), (y, ry, cy) in product(options, repeat=2):
        joint.add(tuple(x[i] * y[j] for i, j in product(range(-4, 5), repeat=2)))
        assert rx + cx == ry + cy
        targets.add((rx, ry))
    assert len(joint) == 1 and len(targets) == 4
    print(f"Sum law agrees at n=4 and differs at n=5. R={r_a},{r_b}. C={c_a},{c_b}.")


def vote_law(magnitudes):
    """Each ordered raw sample has mass proportional to one of five entries."""
    value = trained = 0
    likelihood = [0] * 5
    for i, weight in magnitudes.items():
        value += Q(weight, 16) * Q(i, 8)
        for direction in (-1, 1):
            theta = Q(direction * i, 4)
            for j in range(5):
                q = Q(weight, 32) * (1 + theta) ** j * (1 - theta) ** (4 - j)
                likelihood[j] += q
                sign = (j > 2) - (j < 2)
                trained += q * (1, 4, 6, 4, 1)[j] * theta * sign / 32
    return likelihood, value, trained


def check_valuation():
    law_a, v_a, t_a = vote_law({1: 15, 3: 1})
    law_b, v_b, t_b = vote_law({0: 10, 2: 6})
    assert law_a == law_b and t_a == t_b == Q(33, 512)
    assert v_a - v_b == Q(3, 64)
    # k=7 and four disjoint factors. The grouped signs have one parity tilt.
    rows = tuple(product((-1, 1), repeat=4))
    naive = corrected = mass = 0
    for sample in combinations_with_replacement(rows, 4):
        count = 24 // prod(factorial(x) for x in Counter(sample).values())
        j = sum(prod(row) == 1 for row in sample)
        probability = count * law_a[j] / 16**4
        t1 = Q(prod(map(sum, zip(*sample))), 4)
        for coin in (-1, 1):
            sign = coin if j == 2 else 1 if j > 2 else -1
            mass += probability / 2
            naive += probability * sign * t1 / 4
            corrected += probability * sign * (t1 - coin) / 4
    assert mass == 1 and corrected == t_a < naive
    print(f"Full law agrees at n=4. V={v_a},{v_b}. V4={t_a}. Uncorrected={naive}.")


def matchings(vertices):
    if not vertices:
        yield ()
    for j in range(1, len(vertices)):
        for tail in matchings(vertices[1:j] + vertices[j + 1 :]):
            yield ((vertices[0], vertices[j]),) + tail


def check_transition():
    # Add vertex 0 as a placeholder for the singleton of a five-item cover.
    covers = tuple(matchings(tuple(range(6))))
    for j, expected in ((1, 15), (2, 180), (4, 26880)):
        powers = Counter()
        for selection in product(covers, repeat=j):
            powers[tuple(sorted(sum(selection, ())))] += 1
        weighted = sum(
            count**2 * prod(factorial(m) for m in Counter(edges).values())
            for edges, count in powers.items()
        )
        info = Q(weighted, factorial(j) ** 2)
        assert info == expected
    delta = Q(3, 4) ** 4 * Q(3, 16)
    print(f"Five items. I4={info}. Leading coefficient in H^2={info * delta**2 / 4}.")


def check_misspecification():
    # Add a four-way interaction to the uniform five-sign law. The fifth
    # coordinate is still a fair independent sign, so no rule gains on it.
    covers = tuple(matchings(tuple(range(6))))
    edges = tuple(sorted({e for cover in covers for e in cover}))
    terms = [tuple(edges.index(e) for e in cover) for cover in covers]
    rows = [(1,) + x for x in product((-1, 1), repeat=5)]
    weights = [2 + prod(x[1:5]) for x in rows]
    parity = [prod(x) for x in rows]
    counts = [tuple(x[i] * x[j] for i, j in edges) for x in rows]
    assert sum(weights) == 64 and sum(map(prod, zip(weights, parity))) == 0
    assert all(sum(map(prod, zip(weights, col))) == 0 for col in zip(*counts))
    totals = [0] * len(terms)
    for sample in combinations_with_replacement(range(32), 4):
        multiplicity = 24 // prod(factorial(x) for x in Counter(sample).values())
        weight = multiplicity * prod(weights[i] for i in sample)
        vote = sum(parity[i] for i in sample)
        sign = (vote > 0) - (vote < 0)
        table = tuple(map(sum, zip(*(counts[i] for i in sample))))
        for j, (x, y, z) in enumerate(terms):
            audit = sign * table[x] * table[y] * table[z] if sign else -4
            totals[j] += weight * audit
    means = [Q(x, 8 * 64**4) for x in totals]
    assert Counter(means) == {Q(0): 12, Q(9, 64): 3}
    assert sum(means) / 15 == Q(9, 320)
    print(f"Off model. True gain=0. All-cover audit mean={sum(means) / 15}.")


if __name__ == "__main__":
    check_adaptation()
    check_valuation()
    check_transition()
    check_misspecification()
