"""Register the movie additions to the common grid using only old coefficient columns."""

import csv
import runpy

from movie_density import AUDIT, FINITE, MOVIE_OUT, RESULTS, digest, write_json


def coordinates(path):
    with path.open() as f:
        return [
            tuple(float(row[c]) for c in ("a", "c", "b")) for row in csv.DictReader(f)
        ]


def build():
    definitions = runpy.run_path(str(AUDIT / "candidates.py"))
    common = set(coordinates(FINITE))
    historical = set(coordinates(MOVIE_OUT / "grid.csv"))
    pairs = {(a, c) for a, c, b in historical}
    expanded = (
        common
        | historical
        | {
            (a, c, b)
            for a, c in pairs
            for b in set(definitions["ABS_B"])
            | {max(abs(a), abs(c)) * q for q in definitions["REL_B"]}
        }
    )
    ordered = sorted(expanded, key=lambda r: (r not in definitions["COARSE"], r))
    assert all((a, c, 0) in expanded for a, c, b in expanded)
    assert set(coordinates(MOVIE_OUT / "choices.csv")) <= expanded
    return ordered, common, historical


def tail_coordinates():
    definitions = runpy.run_path(str(AUDIT / "candidates.py"))
    return sorted(
        {
            (r * a, r * c, b)
            for r in (256, 512)
            for a, c in definitions["directions"]()
            for b in set(definitions["ABS_B"]) | {r * q for q in definitions["REL_B"]}
        }
    )


def export():
    all_rules, common, historical = build()
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / "additional-candidates.csv"
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("a", "c", "b"))
        for r in all_rules:
            if r not in common:
                w.writerow(tuple(format(v, ".12g") for v in r))
    tail_file = RESULTS / "tail-candidates.csv"
    tail = tail_coordinates()
    with tail_file.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("a", "c", "b"))
        for r in tail:
            w.writerow(tuple(format(v, ".12g") for v in r))
    write_json(
        RESULTS / "candidate-registration.json",
        {
            "stage_one_grid_sha256": digest(FINITE),
            "stage_one_grid_size": len(common),
            "archived_movie_rules": len(historical),
            "archived_movie_rules_missing_from_stage_one": len(historical - common),
            "archived_movie_backgrounds_missing_from_stage_one": len(
                {(a, c) for a, c, _ in historical} - {(a, c) for a, c, _ in common}
            ),
            "additional_candidates": len(all_rules) - len(common),
            "additional_sha256": digest(path),
            "all_six_levels": len(all_rules),
            "conditional_tail_coordinates": len(tail),
            "conditional_tail_sha256": digest(tail_file),
            "old_winners_in_stage_one": [
                {"a": a, "c": c, "b": b, "included": (a, c, b) in common}
                for a, c, b in coordinates(MOVIE_OUT / "choices.csv")
            ],
            "construction": "Only old coordinate columns; add prior movie triples and the common absolute/relative b families at their backgrounds.",
        },
    )


if __name__ == "__main__":
    export()
