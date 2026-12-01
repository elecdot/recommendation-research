"""Compare original and fresh-checkout evidence, ignoring run-location metadata."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def keyed(rows, fields, values):
    rows = list(rows)
    records = {
        tuple(str(r[k]) for k in fields): tuple(r[v] for v in values) for r in rows
    }
    if len(records) != len(rows):
        raise ValueError(f"duplicate records for {fields}")
    return records


def equal(label, reference, repeat):
    if reference == repeat:
        return
    if isinstance(reference, dict) and isinstance(repeat, dict):
        bad = [
            k
            for k in reference.keys() | repeat.keys()
            if reference.get(k) != repeat.get(k)
        ]
        raise ValueError(f"{label}: {len(bad)} discrepancies; first keys {bad[:3]}")
    raise ValueError(f"{label}: fingerprints differ")


def compare(published, reproduced):
    def main_rows(p):
        return json.loads((p / "provenance.json").read_text())["runs"]

    identity = ["mode", "dataset", "origin", "server"]
    values = ["query_sha256", "configs_sha256", "outcome_sha256", "summary_sha256"]
    main = keyed(main_rows(published), identity, values)
    equal(
        "main and stress event files",
        main,
        keyed(main_rows(reproduced), identity, values),
    )

    def supplement(p):
        return keyed(
            csv.DictReader((p / "supplement-runs.csv").open()),
            ["analysis", "dataset", "origin"],
            ["queries_sha256", "config_sha256", "outcomes_sha256", "summaries_sha256"],
        )

    extra = supplement(published)
    equal("supplement event files", extra, supplement(reproduced))
    original = json.loads((published / "data-provenance.json").read_text())
    fresh = json.loads((reproduced / "data-provenance.json").read_text())
    equal("cleaned data", original["datasets"], fresh["datasets"])
    cat = ["input_sha256", "outcome_sha256"]
    equal(
        "category runs",
        keyed(original["category_runs"], ["dataset", "origin"], cat),
        keyed(fresh["category_runs"], ["dataset", "origin"], cat),
    )
    equal(
        "precision runs",
        keyed(original["precision_runs"], ["dataset", "origin"], ["run_sha256"]),
        keyed(fresh["precision_runs"], ["dataset", "origin"], ["run_sha256"]),
    )
    equal(
        "four-level controls",
        original["four_level_controls"],
        fresh["four_level_controls"],
    )
    numeric = sorted(
        p.name for p in published.glob("*.csv") if p.name != "supplement-runs.csv"
    )
    hashes = {n: digest(published / n) for n in numeric}
    equal("numeric CSVs", hashes, {n: digest(reproduced / n) for n in numeric})
    figures = {
        n: digest(published / n) for n in ["budget-curves.png", "budget-curves.pdf"]
    }
    equal("figures", figures, {n: digest(reproduced / n) for n in figures})
    return dict(
        replay_revision=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=reproduced, text=True
        ).strip(),
        main_and_stress_runs=len(main),
        additional_runs=len(extra),
        category_blocks=len(original["category_runs"]),
        precision_blocks=len(original["precision_runs"]),
        four_level_blocks=len(original["four_level_controls"]),
        numeric_tables_sha256=hashes,
        figures_sha256=figures,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("published", type=Path)
    parser.add_argument("reproduced", type=Path)
    parser.add_argument(
        "--development",
        type=Path,
        help="study directory with independently regenerated choices",
    )
    parser.add_argument("--record", type=Path)
    args = parser.parse_args()
    result = compare(args.published.resolve(), args.reproduced.resolve())
    if args.development:
        names = [
            "choices.csv",
            "category-choices.json",
            "reprice-choices.json",
            "precision-choices.json",
        ]
        chosen = {n: digest(args.published.resolve().parent / n) for n in names}
        equal(
            "development choices",
            chosen,
            {n: digest(args.development / n) for n in names},
        )
        result["development_choices_sha256"] = chosen
    if args.record:
        args.record.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
