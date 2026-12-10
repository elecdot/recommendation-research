"""Account for gains by direct reachability and cold-catalog ties, on fixed choices."""

from itertools import groupby

import numpy as np
from data import ART
from scipy import sparse
from scoring import components, load_fold
from study import RESULTS, SETTINGS, read_rows, write_rows

FIELDS = [
    "ndcg100",
    "direct_dcg",
    "indirect_dcg",
    "cold_dcg",
    "warm_ndcg100",
    "cold_slots",
    "indirect_slots",
    "nonpositive_slots",
    "targets_direct",
    "targets_cold",
]


def top(scores, k=100):
    threshold = np.partition(scores, len(scores) - k)[-k]
    better = np.flatnonzero(scores > threshold)
    tied = np.flatnonzero(scores == threshold)[: k - len(better)]
    take = np.r_[better, tied]
    return take[np.lexsort((take, -scores[take]))]


def run(name, tag, density):
    folder = ART / name
    fold = load_fold(folder, "test")
    x = sparse.load_npz(folder / f"fit-{tag}.npz").tocsr()
    warm = x.getnnz(axis=0) > 0
    links = (x.T @ x).tocsr()
    links.setdiag(0)
    links.eliminate_zeros()
    links.data.fill(1)
    choices = [
        r
        for r in read_rows(RESULTS / "choices.csv")
        if r["dataset"] == name
        and r["fit"] == tag
        and r["density"] == density
        and r["family"] in ("signed", "absolute", "tied", "split", "background")
    ]
    discount = 1 / np.log2(np.arange(100) + 2)
    ideal = np.r_[0, np.cumsum(discount)]
    records, events = [], {}
    for ridge, group in groupby(
        sorted(choices, key=lambda r: float(r["ridge"])), key=lambda r: float(r["ridge"])
    ):
        group = list(group)
        with components(folder, tag, ridge, density, fold) as comp:
            for choice in group:
                events[choice["family"]] = np.zeros((len(fold.sample), len(FIELDS)))
            for start in range(0, len(fold.sample), 48):
                end = min(start + 48, len(fold.sample))
                sl = slice(start, end)
                reached = (fold.h[sl] @ links).toarray() > 0
                labels = fold.labels(start, end)
                e = comp.counts[sl] @ comp.means
                for config in group:
                    a, b = float(config["a"]), float(config["b"])
                    s = comp.positive[sl] + np.float32(b) * comp.magnitude[sl] + np.float32(a - b) * e
                    s[labels == -2] = -np.inf
                    for i, score in enumerate(s):
                        chosen = top(score)
                        categories = reached[i]
                        relevant = labels[i] == 1
                        denom = ideal[min(100, int(relevant.sum()))]
                        credit = discount * relevant[chosen] / denom
                        warm_count = np.count_nonzero(relevant & warm)
                        filtered = score.copy()
                        filtered[~warm] = -np.inf
                        eligible = top(filtered)
                        warm_value = (
                            (discount @ relevant[eligible]) / ideal[min(100, warm_count)]
                            if warm_count
                            else np.nan
                        )
                        events[config["family"]][start + i] = [
                            credit.sum(),
                            credit[categories[chosen]].sum(),
                            credit[warm[chosen] & ~categories[chosen]].sum(),
                            credit[~warm[chosen]].sum(),
                            warm_value,
                            (~warm[chosen]).mean(),
                            (warm[chosen] & ~categories[chosen]).mean(),
                            (score[chosen] <= 0).mean(),
                            categories[relevant].mean(),
                            (~warm[relevant]).mean(),
                        ]
    verified = np.load(folder / f"events-{name}-{tag}-{density}.npz")
    for model, event in events.items():
        np.testing.assert_allclose(event[:, 0], event[:, 1:4].sum(1), atol=1e-12)
        np.testing.assert_allclose(event[:, 0], verified[model][:, 3, 0], atol=1e-7)
        records.append(
            dict(
                model=model,
                n=len(event),
                **{k: f"{v:.9f}" for k, v in zip(FIELDS, np.nanmean(event, axis=0))},
            )
        )
    write_rows(RESULTS / "reachability" / f"{name}-{density}.csv", records)
    np.savez_compressed(folder / f"events-reach-{density}.npz", **events)
    print("reachability", name, flush=True)


if __name__ == "__main__":
    for setting in SETTINGS[:3]:
        run(*setting)
