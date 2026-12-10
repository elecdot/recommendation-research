"""Challenge the learned background with a single log-popularity term times length."""

import argparse
from dataclasses import replace
from itertools import product

import numpy as np
from data import ART
from scipy import sparse
from scoring import Fold, components, load_fold, measure
from study import KS, METRICS, RESULTS, read_rows, write_rows


def with_log_prior(comp, freq):
    warm = freq > 0
    bins = np.floor(np.log2(freq[warm])).astype(int)
    group_mass = np.bincount(bins, weights=freq[warm], minlength=len(comp.means))
    avg = (group_mass / group_mass.sum()) @ comp.means
    logpop = np.log1p(freq)

    def deviation(v):
        mu = np.average(v, weights=freq)
        return np.sqrt(np.average((v - mu) ** 2, weights=freq))

    # This fixes units for the grid; the only target feature is log(1+frequency).
    scale = deviation(avg) / max(deviation(logpop), 1e-12)
    return replace(
        comp,
        counts=comp.counts.sum(axis=1, keepdims=True),
        means=np.asarray([scale * logpop], np.float32),
    ), scale


def run(name, density, stage, ridges):
    folder = ART / name
    freq = sparse.load_npz(folder / "fit-full.npz").getnnz(axis=0)
    key = f"{name}-{density}"
    path = RESULTS / "additive-validation" / f"{key}.csv"
    selected_path = path.with_name(f"{key}-final.csv")
    if stage == "val":
        small = load_fold(folder, "val", 1024)
        full = load_fold(folder, "val")
        other = np.setdiff1d(full.sample, small.sample)
        idx = np.sort(np.random.default_rng(48791).choice(other, min(2048, len(other)), False))
        rows, final = [], []
        for ridge in ridges:
            with components(folder, "full", ridge, density, small) as comp:
                model, scale = with_log_prior(comp, freq)
                pairs = list(
                    product(
                        (-8, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8),
                        (-8, -4, -2, -1, -0.5, -0.25, 0, 0.25, 0.5, 1, 2, 4, 8),
                    )
                )

                def evaluate(pairs, current=model):
                    return measure(current, small, [(b + g, b) for b, g in pairs], [100])[
                        :, :, 0, 0
                    ].mean(0)

                v = evaluate(pairs)
                c, g = pairs[int(v.argmax())]

                def local(z):
                    step = 0.25 * max(0.5, abs(z))
                    return (z - step, z, z + step)

                extra = sorted(set(product(local(c), local(g))) - set(pairs))
                values = np.r_[v, evaluate(extra)]
                part = [
                    {
                        "ridge": ridge,
                        "c": c,
                        "gamma": g,
                        "scale": scale,
                        "n": len(small.sample),
                        "ndcg100": f"{s:.9f}",
                    }
                    for (c, g), s in zip(pairs + extra, values)
                ]
                rows.extend(part)
            top = [r.copy() for r in sorted(part, key=lambda r: -float(r["ndcg100"]))[:3]]
            if len(idx):
                fold = Fold(
                    *(m[idx] for m in (full.h, full.y, full.dislikes, full.known_dislikes)), idx
                )
                with components(folder, "full", ridge, density, fold) as comp:
                    model, _ = with_log_prior(comp, freq)
                    vv = measure(model, fold, [(r["c"] + r["gamma"], r["c"]) for r in top], [100])[
                        :, :, 0, 0
                    ].mean(0)
                for r, w in zip(top, vv):
                    n = r["n"] + len(idx)
                    r.update(ndcg100=f"{(r['n'] * float(r['ndcg100']) + len(idx) * w) / n:.9f}", n=n)
            final.extend(top)
        write_rows(path, rows)
        write_rows(selected_path, final)
    else:
        best = max(read_rows(selected_path), key=lambda r: float(r["ndcg100"]))
        fold = load_fold(folder, "test")
        with components(folder, "full", float(best["ridge"]), density, fold) as comp:
            model, _ = with_log_prior(comp, freq)
            b, g = float(best["c"]), float(best["gamma"])
            event = measure(model, fold, [(b + g, b)], KS)[:, 0]
        np.save(folder / f"events-additive-{density}.npy", event.astype(np.float32))
        write_rows(
            RESULTS / "additive-test" / f"{key}.csv",
            [
                dict(k=k, **{m: f"{v:.9f}" for m, v in zip(METRICS, avg)})
                for k, avg in zip(KS, event.mean(0))
            ],
        )
    print("log prior", stage, key, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    p.add_argument("dataset")
    p.add_argument("density")
    p.add_argument("ridge", type=float, nargs="*")
    a = p.parse_args()
    run(a.dataset, a.density, a.stage, a.ridge)
