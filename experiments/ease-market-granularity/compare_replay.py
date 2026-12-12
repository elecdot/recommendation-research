"""Cross-check an isolated rebuild with the published data, choices and score estimates."""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

from reproduce import ART, MARKER, PATH, ROOT


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def load(p):
    return json.loads(p.read_text())


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def keyed(p, keys):
    rows = read(p)
    data = {tuple(row[k] for k in keys.split()): row for row in rows}
    assert len(rows) == len(data)
    return data


def compare(replay, final):
    clone = Path(replay).resolve()
    marker = load(clone / MARKER.relative_to(ROOT))
    assert marker["clone"] == str(clone) and marker["source"] == str(ROOT)
    src = ROOT / PATH
    dest = clone / PATH
    results = []

    def record(stage, component, quantity, n, same, delta=None):
        results.append(
            {
                "stage": stage,
                "file": component,
                "quantity": quantity,
                "entries": n,
                "identical": same,
                "max_abs_change": delta,
            }
        )

    def present(path):
        if final:
            assert (dest / path).is_file(), path
        return (dest / path).is_file()

    for name in (
        "results/bright/split.json",
        "results/fsq/split.json",
        "transfer/results/split.json",
        "fragment/results/split.json",
        "results/market-reference-fits.csv",
        "results/resolution/worlds.csv",
        "results/worlds/screen/00-pilot.json",
        "results/worlds/screen/00-margins.json",
    ):
        if not present(name):
            continue
        ok = sha(src / name) == sha(dest / name)
        record("scope", name, "bytes", 1, int(ok))
    for tag in ("bright", "fsq", "yelp"):
        folder = Path("results") / tag
        row_file = folder / "models.csv"
        if present(row_file):
            base, new = keyed(src / row_file, "label"), keyed(dest / row_file, "label")
            assert base.keys() == new.keys()
            for kind in ("payload_bytes", "file_sha256", "valid_ndcg100"):
                size = len(base)
                same = sum(base[k][kind] == new[k][kind] for k in base)
                d = (
                    max(abs(float(base[k][kind]) - float(new[k][kind])) for k in base)
                    if kind != "file_sha256"
                    else None
                )
                record("build", str(row_file), kind, size, same, d)
            old = clone / ART.relative_to(ROOT) / "two-thread" / tag / PATH / row_file
            if old.exists():
                first = keyed(old, "label")
                for kind in ("file_sha256", "valid_ndcg100"):
                    same = sum(base[k][kind] == first[k][kind] for k in base)
                    d = (
                        max(abs(float(base[k][kind]) - float(first[k][kind])) for k in base)
                        if kind != "file_sha256"
                        else None
                    )
                    record("sensitivity", str(row_file), "two_thread_" + kind, len(base), same, d)
        path = folder / "pre-assessment.json"
        if present(path):
            orig, new = load(src / path), load(dest / path)
            for field in ("training", "labels", "arms", "contrasts"):
                record("lock", str(path), field, 1, int(orig[field] == new[field]))
        for role in {"bright": ["test"], "fsq": ["test", "chronology", "suffix"], "yelp": []}[tag]:
            file = folder / (role + "-cohort.json")
            if present(file):
                old, new = load(src / file), load(dest / file)
                record(
                    "mask",
                    str(file),
                    "binary matrices",
                    2,
                    sum(a == b for a, b in zip(old["binary"], new["binary"])),
                )
    for tag in ("fsq-test", "fsq-chronology", "fsq-suffix", "yelp-development", "bright-test"):
        folder = Path("results/assessment") / tag
        if present(folder / "manifest.json"):
            old, new = (load(loc / folder / "manifest.json") for loc in (src, dest))
            x, y = ({q["part"]: q for q in outcome["records"]} for outcome in (old, new))
            assert x.keys() == y.keys()
            assert x["packed"]["indices"].keys() == y["packed"]["indices"].keys()
            hashes = x["packed"]["indices"]
            record(
                "lists",
                str(folder),
                "top 500 IDs",
                len(hashes),
                sum(v == y["packed"]["indices"][k] for k, v in hashes.items()),
            )
            values = {k: v for f in x.values() for k, v in f["files"].items()}
            second = {k: v for f in y.values() for k, v in f["files"].items()}
            record(
                "records",
                str(folder),
                "event hashes",
                len(values),
                sum(v == second[k] for k, v in values.items()),
            )
    plans = [
        ("results/worlds/recurrence.csv", "pool contrast k", "observed world_mean hits"),
        ("results/resolution/frequencies.csv", "bank contrast", "real mean hits"),
        ("fragment/results/test-primary.csv", "name", "delta lo16 hi16"),
        ("fragment/results/test-scores.csv", "block arm score", "mean"),
        ("transfer/results/results.csv", "id", "delta lo_16 hi_16"),
        ("transfer/results/pruning.csv", "id", "delta lo_22 hi_22"),
        ("transfer/results/scores.csv", "model k", "ndcg"),
    ]
    for root in sorted((src / "results/assessment").iterdir()):
        for f, keys, cols in (
            ("conditional", "id", "delta"),
            ("propagation", "id", "delta lo_37 hi_37"),
            ("scores", "model k", "ndcg"),
            ("support", "lhs rhs", "delta"),
            ("popularity", "model", "item_recall"),
        ):
            path = root / (f + ".csv")
            if path.is_file():
                plans.append((str(path.relative_to(src)), keys, cols))
    for path, keys, numbers in plans:
        if not present(path):
            continue
        original, replica = keyed(src / path, keys), keyed(dest / path, keys)
        assert original.keys() == replica.keys(), path
        for key in numbers.split():
            shift = [abs(float(original[k][key]) - float(replica[k][key])) for k in original]
            record("outcomes", path, key, len(shift), shift.count(0.0), max(shift))
    diff = [r for r in results if r["entries"] != r["identical"]]
    print("Completed", len(results), "checks,", len(diff), "non-identical")
    for case in diff:
        print(case)
    if final:
        target = src / "results/replication.csv"
        with target.open("w") as f:
            output = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
            output.writeheader()
            output.writerows(results)
        print("Replayed revision", marker["commit"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path")
    p.add_argument("--final", action="store_true")
    args = p.parse_args()
    compare(args.path, args.final)
