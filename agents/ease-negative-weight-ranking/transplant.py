"""Cross the base ranking and the negative residual across independently sampled fits."""

from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from data import ART
from fit import fit
from repeated_thinning import common_fold, crossed_interval, draw_graphs
from scipy import sparse
from scoring import components, library, load_fold, rank_block
from study import RESULTS, write_rows


def fields(folder, graph, name, fold):
    sparse.save_npz(folder / f"fit-{name}.npz", graph)
    fit(folder, name, 80)
    with components(folder, name, 80, "full", fold) as comp:
        expected = comp.counts @ comp.means
        return comp.positive - expected, comp.magnitude - expected


def run():
    folder = ART / "ml-1m"
    x = sparse.load_npz(folder / "fit-full.npz").tocsr()
    f = load_fold(folder, "test")
    sets = ("cap8", "matched")
    fun = library()
    ks = np.asarray([100], np.int32)
    coeff = np.asarray([[-1, 0], [1, 0]], np.float32)
    rows, all_effects = [], {}
    for seed in range(71621, 71637):
        graphs = dict(zip(sets, draw_graphs(x, seed)))
        warm = np.logical_and(*(g.getnnz(axis=0) > 0 for g in graphs.values()))
        fold = common_fold(f, warm)
        labels = fold.labels(0, len(f.sample))
        eligible = labels != -2
        with TemporaryDirectory(dir=ART, prefix="transplant-") as tmp:
            arrays = {n: fields(Path(tmp), g, n, fold) for n, g in graphs.items()}
        deviations = {}
        for n, (_, r) in arrays.items():
            count = eligible.sum(1)
            mean = np.sum(r, axis=1, where=eligible, dtype=np.float64) / count
            var = np.sum((r - mean[:, None]) ** 2, axis=1, where=eligible) / count
            deviations[n] = np.sqrt(var)
        for mode in ("native_units", "matched_spread"):
            values = {}
            for base_name, res_name in product(sets, repeat=2):
                base = arrays[base_name][0]
                residual = arrays[res_name][1]
                if mode == "matched_spread" and base_name != res_name:
                    scaling = np.divide(
                        deviations[base_name],
                        deviations[res_name],
                        out=np.zeros(len(base)),
                        where=deviations[res_name] > 0,
                    )
                    residual = np.ascontiguousarray(residual * scaling[:, None], dtype=np.float32)
                result = rank_block(fun, base, residual, base, labels, coeff, ks)[:, :, 0, 0]
                change = result[:, 1] - result[:, 0]
                values[base_name, res_name] = change
                rows.append(
                    {
                        "seed": seed,
                        "mode": mode,
                        "base": base_name,
                        "residual": res_name,
                        "flip": change.mean(),
                    }
                )
            cc, cm, mc, mm = (values[pair] for pair in product(sets, repeat=2))
            diffs = {
                "native_gap": cc - mm,
                "residual_source": ((cc - cm) + (mc - mm)) / 2,
                "base_source": ((cc - mc) + (cm - mm)) / 2,
                "interaction": cc - cm - mc + mm,
            }
            np.testing.assert_allclose(
                diffs["native_gap"], diffs["residual_source"] + diffs["base_source"], atol=1e-12
            )
            for label, array in diffs.items():
                all_effects.setdefault((mode, label), []).append(array)
    out = []
    for (mode, label), v in all_effects.items():
        effect, lo, hi = crossed_interval(v, 36502)
        out.append(
            {"mode": mode, "component": label, "draws": len(v), "effect": effect, "lo": lo, "hi": hi}
        )
    write_rows(RESULTS / "transplant-draws.csv", rows)
    write_rows(RESULTS / "transplant-effects.csv", out)


if __name__ == "__main__":
    run()
