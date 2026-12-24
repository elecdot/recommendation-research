"""Exact finite checks of the forcing and hidden-eligibility reductions."""

from fractions import Fraction
from itertools import product
from math import log, prod

ARMS = range(5)
BITS = tuple(product((0, 1), repeat=len(ARMS)))
BUDGET = 8


def history(path):
    # Three adaptive batches. Arm 4 can be named without being pulled.
    batches = (
        (0, 0, 1),
        (1, 1, 2) if path[2] > 0 else (0, 2, 2),
        (2, 2) if sum(path[3:6]) > 0 else (1, 3),
    )
    seen = [[] for _ in ARMS]
    forced = {}
    signs = iter(path)
    for batch, threshold in zip(batches, (2, 3, 4), strict=True):
        for i in ARMS:
            if len(seen[i]) + batch.count(i) >= threshold:
                forced.setdefault(i, len(seen[i]))
        for i in batch:
            seen[i].append(next(signs))
    scores = [sum(row) for row in seen]
    output = scores.index(max(scores)) if max(scores) > 0 else 4
    forced.setdefault(output, len(seen[output]))
    return seen, forced, output


def forcing(records):
    # Hidden labels are uniform. A sign s has probability (2 + label*s)/4.
    norm = len(BITS) * 4**BUDGET
    total = bad = all_forced_bad = 0
    residual = [0 for _ in ARMS]
    divergence = 0.0
    for seen, forced, output in records:
        prefix = [row[: forced.get(i)] for i, row in enumerate(seen)]
        observed = comparison = 0
        for labels in BITS:
            real = prod(2 + labels[i] * s for i in ARMS for s in seen[i])
            before = prod(2 + labels[i] * s for i in ARMS for s in prefix[i])
            changed = before * 2 ** (BUDGET - sum(map(len, prefix)))
            if not labels[output]:
                bad += real
            if not any(labels[i] for i in forced):
                observed += real
            comparison += changed
            for i, row in enumerate(prefix):
                # Four times (centered sum squared minus predictable variance).
                z = labels[i]
                residual[i] += changed * (
                    (2 * sum(row) - z * len(row)) ** 2 - (4 - z) * len(row)
                )
        ratio = prod(
            1 + prod(Fraction(2 + s, 2) for s in prefix[i]) for i in forced
        )
        assert comparison == observed * ratio
        total += comparison
        all_forced_bad += observed
        divergence += comparison * log(ratio) / norm
    assert total == norm and not any(residual)
    assert 0 < all_forced_bad <= bad <= norm
    assert divergence >= log(norm / all_forced_bad) - 1e-12
    print(f"forcing: KL={divergence:.8f}, error={Fraction(bad, norm)}")


def eligibility(records, symmetric):
    # Signed means 0 and +1/2, with a third mean -1/2 in the symmetric case.
    p = Fraction(1, 8)
    total = error = inactive = null_inactive = null_pulls = 0
    for seen, _, output in records:
        plus = [prod(Fraction(2 + s, 2) for s in row) for row in seen]
        minus = [prod(Fraction(2 - s, 2) for s in row) for row in seen]
        boost = [
            p * (plus[i] - 1 + symmetric * (minus[i] - 1)) for i in ARMS
        ]
        ordinary = prod(1 + x for x in boost)
        total += ordinary
        error += ordinary * (1 - p * plus[output] / (1 + boost[output]))
        mixture = 0
        for active in BITS:
            mass = prod(1 + 2 * active[i] * boost[i] for i in ARMS)
            mixture += mass
            inactive += mass * (1 - active[output])
            null_inactive += 1 - active[output]
            null_pulls += sum(active[i] * len(seen[i]) for i in ARMS)
        assert mixture == len(BITS) * ordinary
    norm = len(BITS) * 2**BUDGET
    assert total == 2**BUDGET
    assert 0 <= inactive <= error * len(BITS)
    assert 2 * null_inactive == norm and 2 * null_pulls == BUDGET * norm
    print(f"{2 + symmetric} means: inactive={inactive / norm}, error={error / total}")


if __name__ == "__main__":
    tree = [history(path) for path in product((-1, 1), repeat=BUDGET)]
    assert any(output == 4 for _, _, output in tree)
    assert any(any(t > 0 for t in forced.values()) for _, forced, _ in tree)
    forcing(tree)
    for three_means in (False, True):
        eligibility(tree, three_means)
