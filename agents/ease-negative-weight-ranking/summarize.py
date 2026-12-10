"""Pair all comparisons by test user and report the frozen primary intervals."""

import argparse
import json

import numpy as np
from data import ART
from scipy import sparse, stats
from study import KS, RESULTS, SETTINGS, read_rows, write_rows


def contrast(left, right, comparisons=1):
    left, right = np.asarray(left, float), np.asarray(right, float)
    delta = left - right
    se = delta.std(ddof=1) / np.sqrt(len(delta))
    width = stats.t.ppf(1 - 0.05 / (2 * comparisons), len(delta) - 1) * se
    return {
        "n": len(delta),
        "left_mean": f"{left.mean():.9f}",
        "right_mean": f"{right.mean():.9f}",
        "diff": f"{delta.mean():.9f}",
        "lo": f"{delta.mean() - width:.9f}",
        "hi": f"{delta.mean() + width:.9f}",
        "se": f"{se:.9f}",
        "win_fraction": f"{np.mean(delta > 0):.6f}",
        "loss_fraction": f"{np.mean(delta < 0):.6f}",
    }


def main(with_followup=False):
    primary, controls, context, pathways, cells = [], [], [], [], []
    choices = read_rows(RESULTS / "choices.csv")
    graphs = []
    for name, fit in dict.fromkeys((n, t) for n, t, _ in SETTINGS):
        graph = sparse.load_npz(ART / name / f"fit-{fit}.npz").tocsr()
        degree = graph.getnnz(axis=0)
        direct = (graph.T @ graph).nnz - np.count_nonzero(degree)
        n = graph.shape[1]
        graphs.append(
            {
                "dataset": name,
                "fit": fit,
                "profiles": graph.shape[0],
                "catalog": n,
                "fit_events": graph.nnz,
                "median_profile": np.median(np.diff(graph.indptr)),
                "warm_items": np.count_nonzero(degree),
                "direct_pairs": direct,
                "direct_fraction": f"{direct / (n * (n - 1)):.9f}",
            }
        )
    write_rows(RESULTS / "graphs.csv", graphs)
    for name, tag, density in SETTINGS:
        folder = ART / name
        file = f"{name}-{tag}-{density}"
        ev = np.load(folder / f"events-{file}.npz")
        setting = {"dataset": name, "fit": tag, "density": density}
        if (name, tag, density) in SETTINGS[:3]:
            for compare in ("tied", "background"):
                primary.append(
                    dict(
                        **setting,
                        comparison=f"split_minus_{compare}",
                        **contrast(ev["split"][:, 3, 0], ev[compare][:, 3, 0], 6),
                    )
                )
            extra = {
                "normalized": np.load(folder / f"events-popularity-{density}.npy"),
                **dict(np.load(folder / "events-graph-full.npz")),
            }
            if with_followup:
                extra["log_prior"] = np.load(folder / f"events-additive-{density}.npy")
            if name != "ml-20m":
                extra["nonnegative"] = np.load(folder / "events-nonnegative.npy")
                extra["unsigned_walk_mixture"] = np.load(folder / "events-walk-mixture.npy")
                for mode in ("missing", "all"):
                    extra[f"ridge_limit_{mode}"] = np.load(
                        folder / f"events-ridge-limit-{name}-{mode}.npy"
                    )
                for other in ("ridge_limit_all", "unsigned_walk_mixture"):
                    for index, k in enumerate(KS):
                        controls.append(
                            dict(
                                **setting,
                                comparison=f"missing_limit_minus_{other}",
                                k=k,
                                **contrast(
                                    extra["ridge_limit_missing"][:, index, 0], extra[other][:, index, 0]
                                ),
                            )
                        )
            for model, arr in {
                **extra,
                **{
                    m: ev[m]
                    for m in (
                        "tied",
                        "background",
                        "degree",
                        "support",
                        "signed",
                        "clip",
                        "absolute",
                        "untied_challenger",
                    )
                },
            }.items():
                for index, k in enumerate(KS):
                    controls.append(
                        dict(
                            **setting,
                            comparison=f"split_minus_{model}",
                            k=k,
                            **contrast(ev["split"][:, index, 0], arr[:, index, 0]),
                        )
                    )
            row = next(
                r
                for r in choices
                if r["dataset"] == name
                and r["fit"] == tag
                and r["density"] == density
                and r["family"] == "split"
            )
            b = float(row["b"])
            m = max(1, abs(b))
            path_ev = np.load(folder / f"events-paths-{file}.npz")
            best = max(
                read_rows(RESULTS / "path-validation" / f"{file}.csv"),
                key=lambda r: float(r["ndcg100"]),
            )
            for label, (ld, li), (rd, ri) in [
                ("separate_minus_common", (float(best["direct"]), float(best["indirect"])), (b, b)),
                ("flip_direct_indirect_zero", (m, 0), (-m, 0)),
                ("flip_indirect_direct_zero", (0, m), (0, -m)),
                ("flip_direct_indirect_positive", (m, m), (-m, m)),
                ("flip_indirect_direct_negative", (-m, m), (-m, -m)),
            ]:
                x, y = path_ev[f"{ld:g}_{li:g}"][:, 3, 0], path_ev[f"{rd:g}_{ri:g}"][:, 3, 0]
                pathways.append(
                    dict(
                        **setting,
                        comparison=label,
                        left_direct=ld,
                        left_indirect=li,
                        right_direct=rd,
                        right_indirect=ri,
                        **contrast(x, y),
                    )
                )
        for comparator in ("tied", "background", "signed", "absolute", "support"):
            context.append(
                dict(
                    **setting,
                    comparison=f"split_minus_{comparator}",
                    **contrast(ev["split"][:, 3, 0], ev[comparator][:, 3, 0]),
                )
            )
        for label in ("fixed", "anchor"):
            for a in (-1, 0, 1):
                left, right = ev[f"{label}_{a}_1"][:, 3, 0], ev[f"{label}_{a}_-1"][:, 3, 0]
                cells.append(dict(**setting, fit_choice=label, background=a, **contrast(left, right)))
    write_rows(RESULTS / "primary.csv", primary)
    write_rows(RESULTS / "controls.csv", controls)
    write_rows(RESULTS / "path-contrasts.csv", pathways)
    write_rows(RESULTS / "across-settings.csv", context)
    write_rows(RESULTS / "factorial.csv", cells)
    capped = np.load(ART / "ml-1m/events-ml-1m-cap8-full.npz")
    matched = np.load(ART / "ml-1m/events-ml-1m-matched-full.npz")
    rows = []
    for a in (-1, 0, 1):
        k, l = f"anchor_{a}_1", f"anchor_{a}_-1"
        rows.append(
            dict(
                background=a,
                ridge=80,
                comparison="cap8_flip_minus_matched_flip",
                **contrast(
                    capped[k][:, 3, 0] - capped[l][:, 3, 0], matched[k][:, 3, 0] - matched[l][:, 3, 0]
                ),
            )
        )
    write_rows(RESULTS / "matched-interactions.csv", rows)
    budgets = []
    for dataset in ("yelp", "beer"):
        for mode in ("missing", "all"):
            note = json.loads((ART / dataset / f"two-hop-{mode}.json").read_text())
            budgets.append(dict(dataset=dataset, term=mode, **note))
    write_rows(RESULTS / "limit-budgets.csv", budgets)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--followup", action="store_true")
    main(parser.parse_args().followup)
