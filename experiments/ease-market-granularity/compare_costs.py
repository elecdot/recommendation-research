"""Compare measured implementation sizes and speeds of two runs on the same CPU."""

import argparse
import csv
from pathlib import Path
from statistics import median

from compare_replay import keyed, load
from reproduce import MARKER, PATH, ROOT

MAIN = ("bright", "fsq", "yelp")


def timing_files():
    for name in MAIN:
        yield (
            name,
            "serving",
            f"results/timing/{name}.csv",
            "label payload scratch_bytes median_us p95_us",
        )
    for name in MAIN:
        yield (
            name,
            "additional",
            f"results/posthoc/{name}-cost.csv",
            "label bytes scratch median_us p95_us",
        )
    yield (
        "fsq",
        "retention",
        "results/posthoc/paired-walk-cost.csv",
        "model bytes scratch p50_us p95_us",
    )
    yield (
        "transfer",
        "serving",
        "transfer/results/cpu.csv",
        "model payload workspace median_us p95_us",
    )
    for name in ("bright", "fsq"):
        yield (
            name,
            "distance",
            f"results/posthoc/{name}-spatial-cpu.csv",
            "label payload scratch median p95",
        )
    for name in ("bright", "fsq", "transfer"):
        yield (
            name,
            "mixture",
            f"results/posthoc/{name}-spatial-serving-cpu.csv",
            "arm payload scratch median_us p95_us",
        )


def output(target, rows):
    with target.open("w") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def compare(replay, final):
    other = Path(replay).resolve()
    info = load(other / MARKER.relative_to(ROOT))
    assert info["source"] == str(ROOT) and info["clone"] == str(other) and other != ROOT
    roots = (ROOT / PATH, other / PATH)
    timing = [p / "results/timing" for p in roots]
    for label in ("machine", "build-conditions"):
        old, new = (load(p / f"{label}.json") for p in timing)
        if old != new:
            raise ValueError(f"Comparison requires the same hardware and protocol ({label}).")
    for name in MAIN:
        a, b = (load(p / f"{name}-inputs.json") for p in timing)
        assert all(a[k] == b[k] for k in ("validation_rows", "histories", "history_mean"))
    rows = []
    for name, group, file, keys in timing_files():
        if not final and not (roots[1] / file).is_file():
            continue
        ident, size, tmp, p50, p95 = keys.split()
        orig, rep = (keyed(p / file, ident) for p in roots)
        assert orig.keys() == rep.keys()
        if file == "transfer/results/cpu.csv":
            for directory, target in zip(roots, (orig, rep), strict=True):
                extra = keyed(directory / "transfer/results/prices.csv", "label")
                for label, data in target.items():
                    data[tmp] = extra[label][tmp]
        if group == "serving" and name in MAIN:
            old_peak, new_peak = (keyed(p / f"{name}-peak.csv", "label") for p in timing)
            assert old_peak.keys() == new_peak.keys()
        else:
            old_peak = new_peak = {}
        for label, row in orig.items():
            other_row = rep[label]
            assert row[size] == other_row[size] and row[tmp] == other_row[tmp], (group, name, label)
            if "sha" in row:
                assert row["sha"] == other_row["sha"]
            values = [float(d[q]) for q in (p50, p95) for d in (row, other_row)]
            assert min(values) > 0 and values[0] <= values[2] and values[1] <= values[3]
            rows.append(
                {
                    "dataset": name,
                    "series": group,
                    "model": label[0],
                    "bytes": row[size],
                    "scratch_bytes": row[tmp],
                    "original_us": values[0],
                    "replay_us": values[1],
                    "ratio": values[1] / values[0],
                    "original_p95_us": values[2],
                    "replay_p95_us": values[3],
                    "original_peak_bytes": old_peak.get(label, {}).get("after_requests", ""),
                    "replay_peak_bytes": new_peak.get(label, {}).get("after_requests", ""),
                }
            )
    builds = []
    a, b = (keyed(p / "build.csv", "name job") for p in timing)
    assert a.keys() == b.keys()
    for key, first in a.items():
        second = b[key]
        assert first["payload"] == second["payload"]
        assert first["verified"] == second["verified"] == "True"
        builds.append(
            {
                "dataset": key[0],
                "stage": key[1],
                "bytes": first["payload"],
                "original_seconds": first["seconds"],
                "replay_seconds": second["seconds"],
                "original_peak_bytes": first["peak"],
                "replay_peak_bytes": second["peak"],
            }
        )
    for series in sorted({r["series"] for r in rows}):
        ratios = [r["ratio"] for r in rows if r["series"] == series]
        print(series, len(ratios), [round(method(ratios), 5) for method in (min, median, max)])
    if final:
        output(roots[0] / "results/replication-cpu.csv", rows)
        output(roots[0] / "results/replication-build.csv", builds)
    print(len(rows), "pairs of CPU measurements and", len(builds), "pairs of build records")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path")
    p.add_argument("--final", action="store_true")
    args = p.parse_args()
    compare(args.path, args.final)
