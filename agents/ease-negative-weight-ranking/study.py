"""Validate scoring rules, freeze their choices, then evaluate held-out users."""

import argparse
import csv
from itertools import groupby, product

import numpy as np
from data import ART, RESULTS
from fit import fit as fit_model
from scoring import components, load_fold, measure

GRID = [-2, -1, -0.5, 0, 0.5, 1, 2]
METRICS = ["ndcg", "recall", "capped_recall", "dislike_recall"]
KS = [10, 20, 50, 100, 500]
SETTINGS = [
    ("ml-20m", "full", "full"),
    ("yelp", "full", "p01"),
    ("beer", "full", "p01"),
    ("ml-20m", "full", "p01"),
    ("yelp", "full", "full"),
    ("beer", "full", "full"),
    ("ml-1m", "full", "full"),
    ("ml-1m", "cap8", "full"),
    ("ml-1m", "matched", "full"),
]


def write_rows(path, rows):
    rows = list(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".partial.csv")
    with partial.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    partial.replace(path)


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def validate(name, tag, ridges, densities, grid, replace=False):
    folder = ART / name
    fold = load_fold(folder, "val", sample_size=1024)
    for ridge in ridges:
        fit_model(folder, tag, ridge)
        for density in densities:
            key = f"{name}-{tag}-{density}-{ridge:g}"
            path = RESULTS / "validation" / f"{key}.csv"
            if path.exists() and not replace:
                continue
            rows = []
            with components(folder, tag, ridge, density, fold, need_support=True) as comp:
                for reference, signal in [
                    ("item", "actual"),
                    ("degree", "actual"),
                    ("item", "support"),
                ]:
                    pairs = list(product(grid, repeat=2))
                    values = measure(comp, fold, pairs, [100], reference, signal)
                    for (a, b), value in zip(pairs, values[:, :, 0, 0].mean(axis=0)):
                        rows.append(
                            {
                                "dataset": name,
                                "fit": tag,
                                "density": density,
                                "ridge": ridge,
                                "reference": reference,
                                "signal": signal,
                                "a": a,
                                "b": b,
                                "n": len(fold.sample),
                                "ndcg100": f"{value:.9f}",
                                "magnitude_threshold": f"{comp.cutoff:.10g}",
                            }
                        )
            write_rows(path, rows)
            print(f"validated {key}", flush=True)


def families(row):
    a, b = float(row["a"]), float(row["b"])
    if row["signal"] == "support":
        return ["support"]
    if row["reference"] == "degree":
        return ["degree"]
    names = ["split"]
    if a == b:
        names.append("tied")
        fixed = {-1: "signed", 0: "clip", 1: "absolute"}
        if a in fixed:
            names.append(fixed[a])
    if b == 0:
        names.append("background")
    return names


def freeze():
    chosen = []
    for name, tag, density in SETTINGS:
        pool = []
        for path in sorted((RESULTS / "final-validation").glob(f"{name}-{tag}-{density}-*.csv")):
            pool.extend(read_rows(path))
        if not pool:
            raise ValueError(f"Missing validation for {name} {tag} {density}")
        best = {}
        for row in pool:
            for family in families(row):
                # Nested simpler choices win exact validation ties.
                rank = (
                    float(row["ndcg100"]),
                    -abs(float(row["b"])),
                    -abs(float(row["a"]) - float(row["b"])),
                    -float(row["ridge"]),
                )
                if family not in best or rank > best[family][0]:
                    best[family] = (rank, row)
        for family, (_, row) in sorted(best.items()):
            chosen.append(dict(family=family, **row))
        distinct = [
            r
            for r in pool
            if r["reference"] == "item"
            and r["signal"] == "actual"
            and abs(float(r["a"]) - float(r["b"])) >= 0.25
        ]
        challenger = max(distinct, key=lambda r: float(r["ndcg100"]))
        chosen.append(dict(family="untied_challenger", **challenger))
        # One common fitted matrix lets us change either sign with the other fixed.
        for label, ridge in [
            ("fixed", float(best["signed"][1]["ridge"])),
            (
                "anchor",
                {"ml-20m": 500, "yelp": 128, "beer": 32, "ml-1m": 500 if tag == "full" else 80}[name],
            ),
        ]:
            for cell in pool:
                a, b = float(cell["a"]), float(cell["b"])
                if (
                    float(cell["ridge"]) == ridge
                    and cell["reference"] == "item"
                    and cell["signal"] == "actual"
                    and a in (-1, 0, 1)
                    and b in (-1, 0, 1)
                ):
                    chosen.append(dict(family=f"{label}_{a:g}_{b:g}", **cell))
        published = {
            ("ml-20m", "full"): (500, 500, None),
            ("yelp", "p01"): (1024, None, 128),
            ("beer", "p01"): (2048, None, 32),
        }
        for coeff, label, ref_ridge in zip(
            (-1, 0, 1), ("signed", "clip", "absolute"), published.get((name, density), ())
        ):
            if ref_ridge is not None:
                source = next(
                    r
                    for r in pool
                    if float(r["ridge"]) == ref_ridge
                    and float(r["a"]) == float(r["b"]) == coeff
                    and r["reference"] == "item"
                    and r["signal"] == "actual"
                )
                chosen.append(dict(family=f"published_{label}", **source))
    write_rows(RESULTS / "choices.csv", chosen)


def test(name, tag, densities):
    folder = ART / name
    fold = load_fold(folder, "test")
    choices = read_rows(RESULTS / "choices.csv")
    choices = [r for r in choices if r["dataset"] == name and r["fit"] == tag]
    if not choices:
        raise ValueError(f"No frozen choices for {name}/{tag}")
    for density in densities:
        selected = [r for r in choices if r["density"] == density]
        outputs, rows = {}, []
        for ridge, subset in groupby(
            sorted(selected, key=lambda r: float(r["ridge"])), key=lambda r: float(r["ridge"])
        ):
            subset = list(subset)
            with components(
                folder,
                tag,
                ridge,
                density,
                fold,
                need_support=any(r["signal"] == "support" for r in subset),
            ) as comp:
                key = lambda r: (r["reference"], r["signal"])
                for (ref, signal), group in groupby(sorted(subset, key=key), key=key):
                    configs = list(group)
                    pairs = [(float(r["a"]), float(r["b"])) for r in configs]
                    unique = list(dict.fromkeys(pairs))
                    values = measure(comp, fold, unique, KS, ref, signal)
                    for cfg, pair in zip(configs, pairs):
                        family = cfg["family"]
                        event = values[:, unique.index(pair)]
                        outputs[family] = event.astype(np.float32)
                        for i, k in enumerate(KS):
                            rows.append(
                                dict(
                                    family=family,
                                    k=k,
                                    n=len(event),
                                    **{m: f"{v:.9f}" for m, v in zip(METRICS, event[:, i].mean(0))},
                                )
                            )
            print(f"tested {name}/{tag}/{density} ridge={ridge:g}", flush=True)
        output = f"{name}-{tag}-{density}"
        np.savez_compressed(folder / f"events-{output}.npz", **outputs)
        write_rows(RESULTS / "test" / f"{output}.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    v = sub.add_parser("validate")
    v.add_argument("dataset")
    v.add_argument("fit")
    v.add_argument("ridge", type=float, nargs="+")
    v.add_argument("--grid", type=float, nargs="+", default=GRID)
    v.add_argument("--replace", action="store_true")
    t = sub.add_parser("test")
    t.add_argument("dataset")
    t.add_argument("fit")
    for parser in (v, t):
        parser.add_argument("--densities", nargs="+", choices=["full", "p01"], default=["full", "p01"])
    sub.add_parser("freeze")
    args = p.parse_args()
    if args.action == "validate":
        validate(args.dataset, args.fit, args.ridge, args.densities, args.grid, args.replace)
    elif args.action == "freeze":
        freeze()
    else:
        test(args.dataset, args.fit, args.densities)
