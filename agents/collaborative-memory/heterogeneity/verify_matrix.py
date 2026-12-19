"""Checks for the matrix review, using no external data.

The three-way example uses independent inclusion-exclusion on a shifted grid.
The stress replay calls only the synthetic generators and reads summary rows.
"""

from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
from pathlib import Path


FEATURES = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))


def polarized(rows):
    """The alternating n-th difference of a table probability polynomial."""
    n = len(rows)
    weights = Counter()
    for k in range(n + 1):
        for subset in combinations(rows, k):
            a = tuple(1 + subset.count(i) for i in range(len(FEATURES)))
            weights[a] += (-1) ** (n - k) * sum(a) ** n
    return weights


def table(a, n):
    law = Counter({(0, 0): 1})
    for _ in range(n):
        nxt = Counter()
        for (x, y), mass in law.items():
            for (dx, dy), w in zip(FEATURES, a, strict=True):
                nxt[x + dx, y + dy] += w * mass
        law = nxt
    assert law.total() == sum(a) ** n
    return law


def common_law(n):
    ref = polarized((0,) * n)
    shifts = []
    envelope = Counter()
    for j in (1, 3):
        shift = polarized((j, j + 1) + (0,) * (n - 2))
        shift.subtract(ref)
        assert shift.total() == 0
        shifts.append(shift)
        envelope.update({a: 2 * abs(w) for a, w in shift.items()})
    mass = envelope.total()
    laws, moments, summaries = [], [], []
    for shift in (Counter(), *shifts):
        prior = envelope.copy()
        prior.update(shift)
        assert min(prior.values()) >= 0 and prior.total() == mass
        row = [Q(0)] * 5
        law = Counter()
        cov = [Q(0)] * 3
        for a, w in prior.items():
            assert min(a) > 0
            for y, count in table(a, n).items():
                law[y] += Q(count * w, sum(a) ** n * mass)
            for j, val in enumerate(a):
                row[j] += Q(val * w, sum(a) * mass)
            x, y = a[1] - a[2], a[3] - a[4]
            for j, entry in enumerate((x * x, x * y, y * y)):
                cov[j] += Q(entry * w, sum(a) ** 2 * mass)
        assert law.total() == sum(row) == 1
        assert row[1] == row[2] and row[3] == row[4]
        assert cov[0] > 0 and cov[2] > 0 and cov[1] == 0
        second = (2 * row[1], 0, 2 * row[3])
        summary = tuple(r + (n - 1) * v for r, v in zip(second, cov, strict=True))
        laws.append(law)
        moments.append(row)
        summaries.append(summary)
    assert laws[0] == laws[1] == laws[2]
    assert summaries[0] == summaries[1] == summaries[2]
    gap = Q(factorial(n - 1), mass)
    for j in (1, 2):
        for i in range(5):
            delta = -2 if i == 0 else int((i + 1) // 2 == j)
            assert moments[j][i] - moments[0][i] == gap * delta
    print(f"three priors n={n}, common cells={len(laws[0])}, gap={gap}, D={summaries[0][0]} I")


def singular_direction():
    # Half uniform plus half of each of the two cubic extremizers.
    rows = ((2, 1, 4, 1), (1, 4, 1, 2))
    moments = [
        [sum(Q(p * x**j, 8) for x, p in enumerate(w)) for j in (1, 2, 3)]
        for w in rows
    ]
    assert moments[0][:2] == moments[1][:2]
    assert moments[1][2] - moments[0][2] == Q(3, 4)
    print("common singular direction, first two moments", moments[0][:2], "cubic gap=3/4")


def parity_moment(n, direction):
    """Odd triple of the singleton sums. Compute without floating-point roots.

    For each partition of three factors into rows, conditional moments of
    singleton or pair subsets carry one Rademacher and a scale factor.
    """
    gamma = Q(1, 4)
    total = 0
    for labels in product(range(3), repeat=3):
        if sorted(set(labels)) != list(range(max(labels) + 1)):
            continue
        blocks = max(labels) + 1
        choices = Q(factorial(n), factorial(n - blocks) * factorial(blocks))
        coef = choices
        powers = Counter()
        for block in range(blocks):
            subset = {i for i, label in enumerate(labels) if label == block}
            if len(subset) == 3:
                coef *= direction * gamma
            elif len(subset) == 2:
                powers[(set(range(3)) - subset).pop()] += 1
                coef *= -direction
            else:
                powers[subset.pop()] += 1
        if all(count % 2 == 0 for count in powers.values()):
            total += coef * (gamma / (n - 1)) ** (powers.total() // 2)
    assert total / n == -2 * direction * gamma
    return total / n


def synthetic_stress():
    import stress

    with Path(__file__).with_name("stress.csv").open(newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["case"] in ("positive", "negative")]
    lookup = {(r["case"], int(r["n"]), r["method"]): r for r in rows}
    assert len(lookup) == len(rows) == 30
    for n in (32, 128, 512):
        third = []
        for design, direction in enumerate((1, -1)):
            third.append(parity_moment(n, direction))
            setup = stress.witnesses(n, direction)
            for result in stress.generate(design, n, 512, setup):
                saved = lookup.pop((result["case"], n, result["method"]))
                for key, value in result.items():
                    actual = f"{value:.11g}" if isinstance(value, float) else str(value)
                    assert saved[key] == actual, (key, saved[key], actual)
        print(f"n={n}, 10 synthetic rows match, normalized singleton triple={third}")
    assert not lookup


if __name__ == "__main__":
    for size in (2, 4, 7):
        common_law(size)
    singular_direction()
    synthetic_stress()
