"""Expand boundary choices on validation and adjudicate finalists on more users."""

import argparse
from itertools import product

import numpy as np
from data import ART
from scoring import Fold, components, load_fold, measure
from study import RESULTS, families, read_rows, write_rows


def family_candidates(known, ref, signal):
    all_pairs = list(known)
    yield "free", all_pairs
    if (ref, signal) == ("item", "actual"):
        yield "tied", [p for p in all_pairs if p[0] == p[1]]
        yield "background", [p for p in all_pairs if p[1] == 0]


def peak(values, known):
    return max(values, key=lambda p: (known[p], -abs(p[1]), -abs(p[0] - p[1])))


def proposals(known, ref, signal, fraction):
    result = set()
    for name, values in family_candidates(known, ref, signal):
        a, b = peak(values, known)

        def nearby(x):
            if fraction == 0:
                if abs(x) >= 2:
                    return {x, *(np.sign(x) * k for k in (1, 4, 8, 16, 32))}
                return {x - 0.5, x, x + 0.5}
            step = fraction * max(1, abs(x))
            return {round(float(np.clip(y, -128, 128)), 6) for y in (x - step, x, x + step)}

        if name == "tied":
            result.update((c, c) for c in nearby(a))
        elif name == "background":
            result.update((c, 0) for c in nearby(a))
        else:
            result.update(product(nearby(a), nearby(b)))
    return sorted(result - set(known))


def refine(name, fit, density, ridge):
    key = f"{name}-{fit}-{density}-{ridge:g}"
    base = RESULTS / "validation" / f"{key}.csv"
    path = base.with_name(f"{key}-refined.csv")
    if path.exists():
        return
    originals = read_rows(base)
    fold = load_fold(ART / name, "val", 1024)
    rows = []
    with components(ART / name, fit, ridge, density, fold, need_support=True) as comp:
        for ref, signal in [("item", "actual"), ("degree", "actual"), ("item", "support")]:
            group = [r for r in originals if r["reference"] == ref and r["signal"] == signal]
            known = {(float(r["a"]), float(r["b"])): float(r["ndcg100"]) for r in group}
            for fraction in (0, 0.5, 0.25, 0.125):
                pairs = proposals(known, ref, signal, fraction)
                if not pairs:
                    continue
                scores = measure(comp, fold, pairs, [100], ref, signal)[:, :, 0, 0].mean(0)
                for (a, b), value in zip(pairs, scores):
                    known[a, b] = value
                    rows.append(dict(group[0], a=a, b=b, ndcg100=f"{value:.9f}"))
    write_rows(path, rows)
    print("refined", key, flush=True)


def finalists(name, fit, density, ridge):
    key = f"{name}-{fit}-{density}-{ridge:g}"
    base = RESULTS / "validation" / f"{key}.csv"
    data = read_rows(base) + read_rows(base.with_name(f"{key}-refined.csv"))
    output = RESULTS / "final-validation" / f"{key}.csv"
    if output.exists():
        return
    by_family = {}
    for row in data:
        for fam in families(row):
            by_family.setdefault(fam, []).append(row)
    selected = {}

    def add(row):
        selected[row["reference"], row["signal"], float(row["a"]), float(row["b"])] = row.copy()

    for rows in by_family.values():
        for row in sorted(rows, key=lambda r: -float(r["ndcg100"]))[:3]:
            add(row)
    for row in data:
        if (
            row["reference"] == "item"
            and row["signal"] == "actual"
            and all(float(row[k]) in (-1, 0, 1) for k in ("a", "b"))
        ):
            add(row)
    screen = load_fold(ART / name, "val", 1024)
    full = load_fold(ART / name, "val")
    others = np.setdiff1d(full.sample, screen.sample)
    if len(others):
        idx = np.sort(np.random.default_rng(48791).choice(others, min(2048, len(others)), False))
        fold = Fold(*(m[idx] for m in (full.h, full.y, full.dislikes, full.known_dislikes)), idx)
        with components(ART / name, fit, ridge, density, fold, need_support=True) as comp:
            for ref, signal in [("item", "actual"), ("degree", "actual"), ("item", "support")]:
                pairs = [(a, b) for rr, ss, a, b in selected if (rr, ss) == (ref, signal)]
                result = measure(comp, fold, pairs, [100], ref, signal)[:, :, 0, 0].mean(0)
                for pair, value in zip(pairs, result):
                    row = selected[ref, signal, *pair]
                    count = int(row["n"])
                    total = count + len(idx)
                    score = (count * float(row["ndcg100"]) + len(idx) * value) / total
                    row.update(ndcg100=f"{score:.9f}", n=total)
    write_rows(output, selected.values())
    print("final validation", key, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["refine", "finalists"])
    parser.add_argument("dataset")
    parser.add_argument("fit")
    parser.add_argument("ridge", type=float, nargs="+")
    parser.add_argument("--densities", nargs="+", choices=["full", "p01"], default=["full", "p01"])
    args = parser.parse_args()
    run = refine if args.stage == "refine" else finalists
    for ridge in args.ridge:
        for density in args.densities:
            run(args.dataset, args.fit, density, ridge)
