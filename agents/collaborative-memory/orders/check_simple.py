"""Recheck the registered test given only n and S, with no data-file access.

The frozen score support is every integer in [-44, 51], with repetitions.
The four (n, S) inputs below are the published aggregates in Table 6.
Both optimizers use integer counts. Only the printed decimals are rounded.
"""

from fractions import Fraction
from math import comb, log2, prod

LOW, HIGH = -44, 51
U = 164
PRICE = Fraction(189, 200)
STAKE_EIGHTHS = (1, 2, 4, 6, 8)
THRESHOLD = 20
CASES = (("G", 500, -91), ("E", 2000, -600), ("A", 2000, 3002), ("B", 2000, 3002))


def wealth(histogram, price=PRICE):
    """Return an exact rational mixture for (score, multiplicity) pairs."""
    a, d = price.numerator, price.denominator
    unit = 8 * (U * d + a)
    n = sum(count for _, count in histogram)
    numerator = sum(
        prod((unit + k * (d * score - a)) ** count for score, count in histogram)
        for k in STAKE_EIGHTHS
    )
    return Fraction(numerator, len(STAKE_EIGHTHS) * unit**n)


def extremizers(n, total):
    """Strict concavity of each log factor gives these common extrema."""
    assert n > 0 and LOW * n <= total <= HIGH * n
    base, rest = divmod(total, n)
    most_balanced = [(base, n - rest)]
    if rest:
        most_balanced.append((base + 1, rest))
    high, excess = divmod(total - n * LOW, HIGH - LOW)
    most_spread = [(LOW, n - high - int(excess > 0)), (HIGH, high)]
    if excess:
        most_spread.append((LOW + excess, 1))
    for hist in (most_spread, most_balanced):
        assert all(LOW <= g <= HIGH and count >= 0 for g, count in hist)
        assert sum(count for _, count in hist) == n
        assert sum(g * count for g, count in hist) == total
    return most_spread, most_balanced


def first_possible_purchase(n, price=PRICE):
    """Find the first integer total for which at least one file can buy."""
    def upper(total):
        return wealth(extremizers(n, total)[1], price)

    left, right = LOW * n, HIGH * n
    assert upper(left) < THRESHOLD <= upper(right)
    while right - left > 1:
        middle = (left + right) // 2
        if upper(middle) < THRESHOLD:
            left = middle
        else:
            right = middle
    before, at = upper(left), upper(right)
    assert before < THRESHOLD <= at
    return right, before, at


def histogram_counts(n):
    """Lower half of the Gaussian binomial, with denominator factors first.

    A score shift by -LOW makes the coefficient index S - n*LOW. Reflection
    around the center pairs coefficients of indices j and n*(HIGH-LOW)-j.
    """
    width = HIGH - LOW
    degree = n * width
    coefficients = [1] + [0] * (degree // 2)
    for j in range(1, width + 1):
        for k in range(j, len(coefficients)):
            coefficients[k] += coefficients[k - j]
    for j in range(n + 1, n + width + 1):
        for k in range(len(coefficients) - 1, j - 1, -1):
            coefficients[k] -= coefficients[k - j]
    count = 2 * sum(coefficients) - (coefficients[-1] if degree % 2 == 0 else 0)
    assert min(coefficients) >= 1 and count == comb(n + width, width)
    return coefficients


def main():
    for name, n, total in CASES:
        spread, balanced = extremizers(n, total)
        lower, upper = wealth(spread), wealth(balanced)
        assert lower <= upper
        if total <= 0:
            # All factors decrease with nonnegative price. Check the largest
            # possible wealth at zero, which also follows from AM-GM.
            assert wealth(balanced, Fraction(0)) <= 1 < THRESHOLD
            assert upper <= 1
        else:
            assert lower < THRESHOLD <= upper
        print(f"{name}  n={n}  S={total}  Wmin={float(lower):.12f}  Wmax={float(upper):.12f}")

    for n, expected in ((500, 1164), (2000, 2580)):
        first, before, at = first_possible_purchase(n)
        assert first == expected
        print(f"n={n}  first S={first}  hits/1000={first * 1000 / (n * 9450):.9f}"
              f"  Wmax(S-1)={float(before):.9f}  Wmax(S)={float(at):.9f}")

    n = 2000
    counts = histogram_counts(n)
    peak = max(counts)
    assert counts.index(peak) + n * LOW == 7000
    for total, expected_bits in ((-600, 539), (7000, 540)):
        possibilities = counts[total - n * LOW]
        bits = (possibilities - 1).bit_length()
        assert bits == expected_bits
        print(f"n={n}  S={total}  log2(histograms)={log2(possibilities):.12f}"
              f"  exact replay bits={bits}")
    print("Given only n=2000, S=-600: all terminal nonnegative-price decisions decline (0 bits).")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification.")
    main()
