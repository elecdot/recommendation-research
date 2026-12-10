"""Check model choices under the published liked-minus-disliked ranking utility."""

import argparse
from itertools import groupby

import numpy as np
from data import ART
from scoring import Fold, components, load_fold, measure
from study import KS, RESULTS, families, read_rows, write_rows


def utility(comp, f, pairs, ks, reference, signal):
    reverse = Fold(f.h, f.dislikes, f.y, f.known_dislikes, f.sample)
    good = measure(comp, f, pairs, ks, reference, signal)[:, :, :, 0]
    bad = measure(comp, reverse, pairs, ks, reference, signal)[:, :, :, 0]
    pos = f.y.getnnz(axis=1)
    neg = f.dislikes.getnnz(axis=1)
    length = max(max(ks), int(pos.max()), int(neg.max()))
    prefix = np.r_[0, np.cumsum(1 / np.log2(np.arange(length) + 2))]
    # The upstream ideal includes all desired items, also at short cutoffs.
    for j, k in enumerate(ks):
        good[:, :, j] = (
            good[:, :, j] * prefix[np.minimum(k, pos), None]
            - bad[:, :, j] * prefix[np.minimum(k, neg), None]
        ) / prefix[pos, None]
    return good


def run(stage):
    folder = ART / "beer"
    f = load_fold(folder, "val" if stage == "val" else "test")
    path = RESULTS / "beer-signed-choices.csv"
    if stage == "val":
        pool = []
        for file in sorted((RESULTS / "final-validation").glob("beer-full-p01-*.csv")):
            pool.extend(read_rows(file))
    else:
        pool = read_rows(path)
    records, events = [], {}
    for ridge, rows in groupby(
        sorted(pool, key=lambda r: float(r["ridge"])), key=lambda r: float(r["ridge"])
    ):
        rows = list(rows)
        with components(folder, "full", ridge, "p01", f, need_support=True) as comp:
            key = lambda r: (r["reference"], r["signal"])
            for (ref, signal), subset in groupby(sorted(rows, key=key), key=key):
                subset = list(subset)
                pairs = [(float(r["a"]), float(r["b"])) for r in subset]
                ks = [100] if stage == "val" else KS
                values = utility(comp, f, pairs, ks, ref, signal)
                for row, event in zip(subset, values.transpose(1, 0, 2)):
                    if stage == "val":
                        records.append(dict(row, signed_ndcg100=f"{event.mean():.9f}"))
                    else:
                        events[row["family"]] = event.astype(np.float32)
                        for k, v in zip(ks, event.mean(0)):
                            records.append({"family": row["family"], "k": k, "signed_ndcg": f"{v:.9f}"})
    if stage == "val":
        best = {}
        for row in records:
            for family in families(row):
                if family not in best or float(row["signed_ndcg100"]) > float(
                    best[family]["signed_ndcg100"]
                ):
                    best[family] = row
        assert len(best) == 8
        write_rows(path, [dict(family=fam, **r) for fam, r in sorted(best.items())])
        write_rows(RESULTS / "beer-signed-validation.csv", records)
    else:
        write_rows(RESULTS / "beer-signed-test.csv", records)
        np.savez_compressed(folder / "events-signed-utility.npz", **events)
    print("beer utility", stage, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    run(p.parse_args().stage)
