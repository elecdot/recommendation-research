"""Development check on two elicitation steps. Emit only aggregate statistics."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ARCHIVE = Path("artifacts/collaborative-memory/orders/sushi3-2016.zip")
DIGEST = "4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8"
# Names, not numeric IDs, match between A and B (README-en.txt).
A_TO_B = (0, 1, 2, 3, 4, 6, 7, 8, 26, 29)


def responses():
    assert sha256(ARCHIVE.read_bytes()).hexdigest() == DIGEST
    # Reuse only the training indices of the earlier A-only study.
    take = set(np.random.default_rng(461903).permutation(5000)[:2000])
    base = "sushi3-2016/sushi3"
    with (
        ZipFile(ARCHIVE) as z,
        z.open(base + "a.5000.10.order") as first,
        z.open(base + "b.5000.10.score") as grades,
        z.open(base + "b.5000.10.order") as last,
    ):
        assert next(first).split() == [b"10", b"1"]
        assert next(last).split() == [b"100", b"1"]
        for person, lines in enumerate(zip(first, grades, last, strict=True)):
            if person not in take:
                continue
            a, scores, b = (list(map(int, line.split())) for line in lines)
            assert a[:2] == b[:2] == [0, 10]
            assert sorted(a[2:]) == list(range(10))
            assert len(scores) == 100 and set(scores) <= set(range(-1, 5))
            assert sorted(b[2:]) == [j for j, g in enumerate(scores) if g >= 0]
            assert len(set(b[2:])) == 10
            yield [A_TO_B[j] for j in a[2:]], scores, b[2:]
        assert person == 4999


def main():
    # Give each eligible respondent one vote, equally split among eligible pairs.
    by_pair_grade = defaultdict(lambda: [Fraction(), Fraction()])
    menus = set()
    correct = Fraction()
    eligible = tied = shared = total = 0
    for a, grade, b in responses():
        total += 1
        common = sorted(set(a) & set(b))
        pairs = []
        for i, j in combinations(common, 2):
            shared += 1
            if grade[i] == grade[j]:
                pairs.append((i, j))
        if not pairs:
            continue
        eligible += 1
        menus.add(tuple(sorted(b)))
        tied += len(pairs)
        w = Fraction(1, len(pairs))
        for i, j in pairs:
            early = a.index(i) < a.index(j)
            later = b.index(i) < b.index(j)
            correct += w * (early == later)
            by_pair_grade[i, j, grade[i]][later] += w
    assert total == 2000
    best = sum(max(cell) for cell in by_pair_grade.values())
    assert sum(map(sum, by_pair_grade.values())) == eligible
    print(f"respondents={total} common_pairs={shared} tied_pairs={tied}")
    print(
        f"eligible={eligible} observed_pair_grade_cells={len(by_pair_grade)} "
        f"distinct_B_menus={len(menus)}"
    )
    for label, value in (
        ("earlier_order", correct),
        ("best_on_file_by_pair_grade", best),
        ("difference", correct - best),
    ):
        print(f"{label}={value / eligible} ({float(value / eligible):.6f})")


if __name__ == "__main__":
    main()
