"""Enumerate the finite completion problem and exact loss reports in example.md."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product

# Bu et al., arXiv:2610.07981, Appendix D, equation (8).
TEMPLATES = (("012", "034", "513", "524"), ("013", "024", "512", "534"))
QUERIES = ("01", "02")
RECORDS = ((0, 0), (0, 1), (1, 1))


def gram(rows):
    return Counter(
        pair for row in rows for pair in combinations_with_replacement(sorted(row), 2)
    )


def completion(template, query):
    (basket,) = [row for row in TEMPLATES[template] if set(query) <= set(row)]
    (item,) = set(basket) - set(query)
    return item


def best_hit(code):
    """Decode each message and query by its most frequent answer."""
    encoder = dict(zip(RECORDS, code, strict=True))
    counts = Counter()
    for a, b, draw, query in product(range(2), range(2), range(2), QUERIES):
        message = encoder[tuple(sorted((a, b)))]
        answer = completion((a, b)[draw], query)
        counts[message, query, answer] += 1
    hits = sum(
        max(counts[message, query, completion(t, query)] for t in (0, 1))
        for message, query in product(set(code), QUERIES)
    )
    return Fraction(hits, counts.total())


def loss_profile(fallback_a):
    """Loss in hit probability relative to optimal play for each full record."""
    gains = []
    for record in RECORDS:
        p = Fraction(record.count(0), len(record))
        fallback_hit = fallback_a * p + (1 - fallback_a) * (1 - p)
        gains.append(max(p, 1 - p) - fallback_hit)
    return tuple(gains)


def frontier(states, losses):
    codes = list(product(range(states), repeat=len(RECORDS)))
    # A message may not stand for two distinct conditional losses.
    exact = [code for code in codes if len(set(zip(code, losses))) == len(set(code))]
    return max(map(best_hit, codes)), max(map(best_hit, exact), default=None)


if __name__ == "__main__":
    assert gram(TEMPLATES[0]) == gram(TEMPLATES[1])
    assert [completion(t, q) for q in QUERIES for t in (0, 1)] == list("2314")
    half, full = Fraction(1, 2), Fraction(3, 4)
    for fallback_a, profile, two_states in (
        (half, (half, 0, half), half),
        (1, (0, 0, 1), full),
    ):
        losses = loss_profile(fallback_a)
        assert losses == profile
        print(f"P(fallback A)={fallback_a}  losses=", *losses)
        expected = ((half, None), (full, two_states), (full, full))
        for n, values in enumerate(expected, start=1):
            hit, joint = frontier(n, losses)
            assert (hit, joint) == values
            print(f"states={n}  best_hit={hit}  best_hit_with_exact_loss={joint}")
