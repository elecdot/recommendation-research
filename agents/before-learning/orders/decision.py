"""The smallest height for a wrong item decision at order five.

All entries and groups are synthetic. The final JSON uses integer scores in
units of 1/(32*12). A row assignment may depend on the item split and table.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

import numpy as np


def pair():
    words = np.array(
        [z for z in product((-1, 1), repeat=6) if np.prod(z) == 1], dtype=np.int64
    )
    signs = np.stack((words, -words), axis=-1).reshape(32, 12)
    a = (1 + signs) // 2
    b = a.copy()
    b[:, :2] = a[:, [1, 0]]
    for matrix in (a, b):
        assert np.all(matrix.sum(0) == 16) and np.all(matrix.sum(1) == 6)
    assert Counter(map(tuple, a.T)) == Counter(map(tuple, b.T))
    return a, b


def histogram(x, cols):
    return Counter(map(tuple, x[:, cols]))


def solve(table):
    actions = list(combinations(range(12), 6))
    items = np.full((len(actions), 12), -1, dtype=np.int64)
    items[np.arange(len(actions))[:, None], np.array(actions)] = 1
    signed = table @ items.T
    ranked = np.sort(signed, axis=0)
    scores = ranked[16:].sum(0) - ranked[:16].sum(0)
    best = signed[:, scores == scores.max()].T
    assert np.all(best != 0)
    users = np.sign(best)
    assert np.all(users.sum(1) == 0)
    assert np.all((best * users).sum(1) == scores.max())
    return scores, set(map(tuple, users))


def verify():
    a, b = pair()
    same = 0
    for size in range(1, 6):
        for cols in combinations(range(12), size):
            assert histogram(a, cols) == histogram(b, cols)
            same += 1
    separate = [
        cols
        for cols in combinations(range(12), 6)
        if histogram(a, cols) != histogram(b, cols)
    ]
    assert separate and len(separate) == 64
    assert all(len({j // 2 for j in group}) == 6 for group in separate)
    left, la = solve(a)
    right, ra = solve(b)
    assert la == ra and len(la) == 32
    assert left.max() == right.max() == 72
    # Uniform adversary bounds every mixture from above. Two pure actions
    # with opposite preferences attain that bound after fair mixing.
    ceiling = int(max(left + right))
    outcomes = Counter((int(l), int(r)) for l, r in zip(left, right, strict=True))
    best = int(max(left))
    assert outcomes[best, ceiling - best] and outcomes[ceiling - best, best]
    assert best > ceiling / 2
    result = {
        "users": 32,
        "items": 12,
        "equal_item_histograms_through_order_five": same,
        "different_six_way_histograms": len(separate),
        "balanced_item_actions": len(left),
        "common_optimal_user_assignments": len(la),
        "cell_denominator": int(a.size),
        "score_pairs_and_counts": [[l, r, n] for (l, r), n in sorted(outcomes.items())],
        "oracle_gain": str(Fraction(best, a.size)),
        "best_lottery_floor": str(Fraction(ceiling, 2 * a.size)),
        "minimax_expected_regret": str(Fraction(2 * best - ceiling, 2 * a.size)),
    }
    assert result["minimax_expected_regret"] == "1/32"
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    print(json.dumps(verify(), indent=2))
