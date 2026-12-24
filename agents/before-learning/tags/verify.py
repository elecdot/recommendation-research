"""Exact checks for six binary items. Only synthetic, no training or simulation."""

import json
from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from math import comb


def four_cycles():
    """Use each endpoint of the two triples with equal probability."""
    for low, high in product((0, 2), (3, 5)):
        yield (high, low, 1, 4), Fraction(1, 4)


def three_cycles():
    """Positive and negative parts of the fourth finite difference."""
    for positive, negative in product((0, 2, 4), (1, 3)):
        yield (5, positive, negative), Fraction(comb(4, positive), 16)


def paths(table, cycles, arm):
    # Choose the cycle and starting point before seeing even the first report.
    choices = Counter()
    for cycle, probability in cycles():
        for k, i in enumerate(cycle):
            step = arm * (2 * table[i] - 1)
            j = cycle[(k + step) % len(cycle)]
            assert i != j
            choices[i, j] += probability / len(cycle)
    assert sum(choices.values()) == 1 and all(w >= 0 for w in choices.values())
    return choices


def tally(table, choices, t=0, both=False):
    """Use independent success probabilities (i+1)/7 on item i."""
    words = Counter()
    last = Counter()
    assert not both or t == 1
    for (i, j), weight in choices.items():
        last[j] += weight
        for h in range(int(both) + 1):
            first = Fraction((i + 1 if h else 6 - i), 7) if both else 1
            for k in range(t + 1):
                p = Fraction(comb(t, k) * (j + 1) ** k * (6 - j) ** (t - k), 7**t)
                words[table[i], table[j], h, k] += weight * first * p
    assert sum(words.values()) == 1
    return last, words


def tv(p, q):
    return sum((p - q).values(), Fraction(0))


def verify(cycles, target):
    max_identity = max_one = max_two = Fraction(0)
    pairs = list(product((0, 1), repeat=6))
    for table in pairs:
        plus, minus = (paths(table, cycles, a) for a in (1, -1))
        left, right = (tally(table, w) for w in (plus, minus))
        assert left[1] == right[1]
        max_identity = max(max_identity, tv(left[0], right[0]))

        def discrepancy(t, both=False, table=table, plus=plus, minus=minus):
            return tv(*(tally(table, w, t, both)[1] for w in (plus, minus)))

        one, two = discrepancy(1), discrepancy(1, True)
        max_one = max(max_one, one)
        max_two = max(max_two, two)
        if table == target:
            last = [[str(p[j]) for j in range(6)] for p in (left[0], right[0])]
            identity = tv(left[0], right[0])
            both_tags = two
            repeated = [discrepancy(t) for t in range(9)]
    assert max_two >= max_one > 0
    if cycles is four_cycles:
        assert identity == 1 and both_tags == 0
        assert repeated[:3] == [0, 0, Fraction(2, 49)]
    else:
        assert identity == Fraction(2, 3)
        assert not any(repeated[:4]) and repeated[4] > 0
    assert all(x <= y <= identity for x, y in pairwise(repeated))
    return {
        "all_report_laws_equal": len(pairs),
        "max_last_identity_tv": str(max_identity),
        "max_one_tag_at_last_tv": str(max_one),
        "max_one_tag_at_each_tv": str(max_two),
        "target": {
            "answers": list(target),
            "last_identity_laws": last,
            "last_identity_tv": str(identity),
            "one_tag_at_each_tv": str(both_tags),
            "t_tags_at_last_tv_starting_at_zero": list(map(str, repeated)),
        },
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    print(
        json.dumps(
            {
                "two_triples": verify(four_cycles, (0, 0, 0, 1, 1, 1)),
                "five_and_one": verify(three_cycles, (0, 0, 0, 0, 0, 1)),
            },
            indent=2,
        )
    )
