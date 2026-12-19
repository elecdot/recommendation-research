"""Derive the plot tables for paper.tex from the documented simulation results."""

import argparse
import csv
from pathlib import Path


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def save(path, fields, rows):
    with path.open("w", newline="") as target:
        report = csv.writer(target, lineterminator="\n")
        report.writerow(fields)
        report.writerows(rows)


def render(out, data):
    m = read(data / "monitor.csv")
    results = []
    for d in sorted({float(r["d"]) for r in m}):
        x = [r for r in m if int(r["markets"])==512 and float(r["d"])==d]
        assert len(x)==(21 if d else 7)
        results.append([d, *(max(float(r[k]) for r in x) for k in
                              ("regret", "known_bound_regret", "plugin_regret")),
                        min(d, 1)/2])
    save(out / "grid.csv", ["d", "adapt", "known", "direct", "limit"], results)
    s = read(data / "stress.csv")
    lines = []
    methods = ["homogeneous_formula","two_sizes","linked","all_rows","one_row"]
    for n in sorted({int(r["n"]) for r in s}):
        x = [r for r in s if int(r["n"])==n and r["case"]=="survey"]
        assert sorted(r["method"] for r in x)==sorted(methods)
        vals = {r["method"]: f"{float(r['unclipped_mae'])*1000:.8g}" for r in x}
        lines.append([n, *(vals[k] for k in methods)])
    save(out / "survey.csv", ["n","homogeneous","sizes","linked","all","one"], lines)


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--out", type=Path, default=Path("."))
    cli.add_argument("--data", type=Path, default=Path("."))
    args = cli.parse_args()
    render(args.out, args.data)
