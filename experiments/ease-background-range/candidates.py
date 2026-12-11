"""Freeze coefficient coordinates using only previously published candidate coordinates."""
import csv
import itertools
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "ease-activity-null" / "results"
RADII = (1, 2, 4, 8, 16, 32, 64, 128)
ABS_B = (-8, -4, -2, -1, 0, 1, 1.75, 2, 4, 8)
REL_B = (-2, -1, -.5, -.25, 0, .25, .5, 1, 2)
SMALL = (-4, -2, -1, 0, 1, 2, 4)
COARSE = set(itertools.product(SMALL, SMALL, sorted((*SMALL, 1.75))))


def directions():
    return sorted({(s, 0) for s in (-1, 1)} | {(0, s) for s in (-1, 1)} |
                  {(x, y) for sa, sc in itertools.product((-1, 1), repeat=2)
                   for q in (.125, .25, .5, 1)
                   for x, y in ((sa, sc*q), (sa*q, sc))})


def legacy():
    previous = set()
    for path in (OLD/"selection.csv", OLD/"matched-yelp/grid.csv",
                 OLD/"matched-yelp-second/grid.csv", OLD/"pure-null/grid.csv"):
        with path.open() as f:
            for row in csv.DictReader(f):
                previous.add(tuple(float(row[c]) for c in ("a", "c", "b")))
    assert COARSE <= previous
    return previous


def coordinates():
    archived = legacy()
    pairs = {(a, c) for a, c, _ in archived} | {(0, 0)}
    pairs |= {(r*a, r*c) for r in RADII for a, c in directions()}
    finite = archived | {(a, c, b) for a, c in pairs for b in set(ABS_B) |
                          {max(abs(a), abs(c))*q for q in REL_B}}
    assert all((a, c, 0) in finite for a, c, _ in finite)
    # This preserves the pilot's final tie on insertion order within every archived grid.
    finite = sorted(finite, key=lambda rule: (rule not in COARSE, rule))
    limit = sorted({(a, c, b) for a, c in directions() for b in REL_B} |
                   {(0., 0., -1.), (0., 0., 1.)})
    return finite, limit


def export():
    for name, rules in zip(("candidates", "limit-candidates"), coordinates()):
        with (HERE/f"{name}.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(("a", "c", "b"))
            writer.writerows(tuple(format(float(v), ".12g") for v in rule) for rule in rules)
        print(name, len(rules))


if __name__ == "__main__":
    export()
