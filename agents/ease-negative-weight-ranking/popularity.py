"""Can an ordinary target-frequency correction match splitting the negative mass?"""

import argparse
from itertools import groupby, product

import numpy as np
from data import ART
from scipy import sparse
from scoring import Fold, components, library, load_fold, rank_block
from study import KS, METRICS, RESULTS, read_rows, write_rows


def scores(comp, fold, freq, pairs, ks):
    kernel = library()
    ks = np.asarray(ks, np.int32)
    scale = {beta: np.maximum(1, freq).astype(np.float32) ** (-beta) for _, beta in pairs}
    out = np.empty((len(fold.sample), len(pairs), len(ks), 4))
    for beta, group in groupby(sorted(enumerate(pairs), key=lambda r: r[1][1]), key=lambda r: r[1][1]):
        group = list(group)
        idx = [r[0] for r in group]
        coefs = np.asarray([[r[1][0], 0] for r in group], np.float32)
        for start in range(0, len(out), 64):
            end = min(start + 64, len(out))
            p = np.ascontiguousarray(comp.positive[start:end] * scale[beta])
            m = np.ascontiguousarray(comp.magnitude[start:end] * scale[beta])
            y = fold.labels(start, end)
            out[start:end, idx] = rank_block(kernel, p, m, p, y, coefs, ks)
    return out


def run(name, density, stage, ridges):
    folder = ART / name
    freq = sparse.load_npz(folder / "fit-full.npz").getnnz(axis=0)
    path = RESULTS / "popularity-validation" / f"{name}-{density}.csv"
    selected_path = path.with_name(f"{name}-{density}-final.csv")
    beta_grid = [-0.5, -0.25, -0.125, -0.0625, 0, 0.0625, 0.125, 0.25, 0.5, 1]
    if name == "beer":
        beta_grid = [-2, -1, -0.75] + beta_grid
    if (
        stage == "val"
        and selected_path.exists()
        and min(float(r["beta"]) for r in read_rows(path)) <= min(beta_grid)
    ):
        return
    small = load_fold(folder, "val", 1024)
    if stage == "val":
        rows = []
        for ridge in ridges:
            with components(folder, "full", ridge, density, small) as comp:
                pairs = list(
                    product(
                        (-8, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8),
                        beta_grid,
                    )
                )
                values = scores(comp, small, freq, pairs, [100])[:, :, 0, 0].mean(0)
                best_c, best_beta = pairs[int(values.argmax())]
                more = sorted(
                    set(
                        product(
                            (
                                best_c - 0.25 * max(1, abs(best_c)),
                                best_c,
                                best_c + 0.25 * max(1, abs(best_c)),
                            ),
                            (best_beta - 0.03125, best_beta, best_beta + 0.03125),
                        )
                    )
                    - set(pairs)
                )
                more_values = scores(comp, small, freq, more, [100])[:, :, 0, 0].mean(0)
                for (c, beta), v in zip(pairs + more, np.r_[values, more_values]):
                    rows.append(
                        {
                            "ridge": ridge,
                            "c": c,
                            "beta": beta,
                            "ndcg100": f"{v:.9f}",
                            "n": len(small.sample),
                        }
                    )
        write_rows(path, rows)
        full = load_fold(folder, "val")
        others = np.setdiff1d(full.sample, small.sample)
        finalists = []
        for ridge in ridges:
            top = sorted([r for r in rows if r["ridge"] == ridge], key=lambda r: -float(r["ndcg100"]))[
                :3
            ]
            if len(others):
                idx = np.sort(
                    np.random.default_rng(48791).choice(others, min(2048, len(others)), False)
                )
                fold = Fold(
                    *(m[idx] for m in (full.h, full.y, full.dislikes, full.known_dislikes)), idx
                )
                with components(folder, "full", ridge, density, fold) as comp:
                    v = scores(comp, fold, freq, [(r["c"], r["beta"]) for r in top], [100])[
                        :, :, 0, 0
                    ].mean(0)
                for row, second in zip(top, v):
                    n = len(small.sample) + len(idx)
                    row["ndcg100"] = (
                        f"{(len(small.sample) * float(row['ndcg100']) + len(idx) * second) / n:.9f}"
                    )
                    row["n"] = n
            finalists.extend(top)
        write_rows(selected_path, finalists)
    else:
        winner = max(read_rows(selected_path), key=lambda r: float(r["ndcg100"]))
        fold = load_fold(folder, "test")
        with components(folder, "full", float(winner["ridge"]), density, fold) as comp:
            event = scores(comp, fold, freq, [(float(winner["c"]), float(winner["beta"]))], KS)[:, 0]
        write_rows(
            RESULTS / "popularity-test" / f"{name}-{density}.csv",
            [
                dict(k=k, **{key: f"{v:.9f}" for key, v in zip(METRICS, avg)})
                for k, avg in zip(KS, event.mean(axis=0))
            ],
        )
        np.save(folder / f"events-popularity-{density}.npy", event.astype(np.float32))
    print("popularity", stage, name, density, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    p.add_argument("density")
    p.add_argument("ridge", nargs="*", type=float)
    a = p.parse_args()
    run(a.dataset, a.density, a.stage, a.ridge)
