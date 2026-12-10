"""Intervene separately on negative residuals for observed and unobserved item pairs."""

import argparse
from itertools import product

import numpy as np
from data import ART
from scoring import components, library, load_fold, rank_block
from study import KS, METRICS, RESULTS, SETTINGS, read_rows, write_rows


def measure_paths(comp, fold, a, pairs, ks):
    fun = library()
    out = []
    ks = np.asarray(ks, np.int32)
    coefficients = np.asarray(pairs, np.float32)
    for start in range(0, len(fold.sample), 48):
        end = min(start + 48, len(fold.sample))
        sl = slice(start, end)
        e = comp.counts[sl] @ comp.means
        direct_background = comp.counts[sl] @ comp.direct_means
        direct = np.ascontiguousarray(comp.direct[sl] - direct_background)
        indirect = np.ascontiguousarray((comp.magnitude[sl] - e) - direct)
        pos = np.ascontiguousarray(comp.positive[sl] + np.float32(a) * e)
        out.append(rank_block(fun, pos, direct, indirect, fold.labels(start, end), coefficients, ks))
    return np.concatenate(out)


def run(name, tag, density, stage):
    choice = next(
        r
        for r in read_rows(RESULTS / "choices.csv")
        if r["dataset"] == name
        and r["fit"] == tag
        and r["density"] == density
        and r["family"] == "split"
    )
    ridge, a, b = [float(choice[k]) for k in ("ridge", "a", "b")]
    folder = ART / name
    fold = load_fold(folder, "val" if stage == "val" else "test", 1024 if stage == "val" else 0)
    key = f"{name}-{tag}-{density}"
    path = RESULTS / "path-validation" / f"{key}.csv"
    mult = max(1, abs(b))
    if stage == "val":
        grid = sorted({b, -b, 0, *(mult * c for c in (-4, -2, -1, -0.5, 0.5, 1, 2, 4))})
        pairs = list(product(grid, repeat=2))
    else:
        best = max(read_rows(path), key=lambda r: float(r["ndcg100"]))
        pairs = list(
            dict.fromkeys(
                [
                    (b, b),
                    (float(best["direct"]), float(best["indirect"])),
                    *product((-mult, 0, mult), repeat=2),
                ]
            )
        )
    with components(folder, tag, ridge, density, fold, need_direct=True) as comp:
        events = measure_paths(comp, fold, a, pairs, [100] if stage == "val" else KS)
    if stage == "val":
        rows = [
            {"ridge": ridge, "a": a, "direct": d, "indirect": i, "ndcg100": f"{v:.9f}"}
            for (d, i), v in zip(pairs, events[:, :, 0, 0].mean(0))
        ]
        write_rows(path, rows)
    else:
        rows, store = [], {}
        for (d, i), values in zip(pairs, events.transpose(1, 0, 2, 3)):
            label = f"{d:g}_{i:g}"
            store[label] = values.astype(np.float32)
            for k, avg in zip(KS, values.mean(0)):
                rows.append(
                    dict(direct=d, indirect=i, k=k, **{m: f"{v:.9f}" for m, v in zip(METRICS, avg)})
                )
        write_rows(RESULTS / "path-test" / f"{key}.csv", rows)
        np.savez_compressed(folder / f"events-paths-{key}.npz", **store)
    print("paths", stage, key, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    args = p.parse_args()
    for dataset, tag, density in SETTINGS[:3]:
        run(dataset, tag, density, args.stage)
