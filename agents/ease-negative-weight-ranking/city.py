"""Does the global Yelp sign decision carry over to a history-inferred city?"""

import argparse
from hashlib import file_digest
from itertools import groupby, product
from zipfile import ZipFile

import numpy as np
from data import ART, graph_source_file
from scipy import sparse
from scoring import Fold, components, library, load_fold, rank_block
from study import RESULTS, read_rows, write_rows
from summarize import contrast

HASH = {
    "entity_list.txt": "bb6390ee1568eed802d5113a6b4b38e76402bce88519186d2a99402955571801",
    "kg_final.txt.zip": "c92ffbf82253e8e75e12a14c66e28d1e7bfe8f5746a5e72ae6d48dbde3779444",
    "relation_list.txt": "f5b19de6fc169ec6f4ac9943cce7614d1427b32130a6063f990721b45e636abc",
}


def mapping(path):
    with path.open() as f:
        next(f)
        return {key: int(index) for key, index in (line.strip().rsplit(" ", 1) for line in f)}


def cities():
    source = ART / "kgat-yelp"
    inputs = {source / name: value for name, value in HASH.items()}
    item_path = graph_source_file("yelp2018", "item_list.txt")
    inputs[item_path] = "1091bc824b60561906df552f2f7cb3ec61767b1e46fd4386b44400ae49712007"
    for path, digest in inputs.items():
        with path.open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == digest
    entity = mapping(source / "entity_list.txt")
    business = mapping(item_path)
    id_map = {entity[k]: v for k, v in business.items() if k in entity}
    relations = mapping(source / "relation_list.txt")
    which = {relations["city"]: 0, relations["state"]: 1}
    geo = np.full((len(business), 2), -1, int)
    with ZipFile(source / "kg_final.txt.zip") as archive, archive.open("kg_final.txt") as f:
        for head, rel, tail in (map(int, line.split()) for line in f):
            if rel in which and head in id_map:
                key = id_map[head], which[rel]
                assert geo[key] in (-1, tail)
                geo[key] = tail
    known = (geo >= 0).all(1)
    code = np.full(len(business), -1, int)
    _, code[known] = np.unique(geo[known], axis=0, return_inverse=True)
    return code[np.load(ART / "yelp/item-ids.npy")]


def cohort(f, city):
    known = np.flatnonzero(city >= 0)
    count = int(city.max()) + 1
    lookup = sparse.csr_matrix(
        (np.ones(len(known), np.float32), (known, city[known])), shape=(len(city), count)
    )
    visits = (f.h @ lookup).toarray()
    targets = (f.y @ lookup).toarray()
    modal = visits.argmax(1)
    top = visits[np.arange(len(visits)), modal]
    unique = (top > 0) & ((visits == top[:, None]).sum(1) == 1)
    local = targets[np.arange(len(targets)), modal]
    in_cohort = unique & (local > 0)
    subset = np.flatnonzero(in_cohort)
    g = Fold(*(s[subset] for s in (f.h, f.y, f.dislikes, f.known_dislikes)), subset)
    pool_sizes = np.bincount(city[known])[modal[subset]]
    record = {
        "catalog": len(city),
        "mapped": len(known),
        "cities": count,
        "users": len(visits),
        "unique_history_city": int(unique.sum()),
        "cohort": len(subset),
        "history_mapping": float(visits.sum() / f.h.nnz),
        "target_mapping": float(targets.sum() / f.y.nnz),
        "local_target_share": float(local[subset].sum() / g.y.nnz),
        "median_local_candidates": int(np.median(pool_sizes)),
        "p10_local_candidates": int(np.quantile(pool_sizes, 0.1)),
        "p90_local_candidates": int(np.quantile(pool_sizes, 0.9)),
    }
    return g, modal[subset], record


def score(comp, fold, modal, city, pairs, restricted):
    coeff = np.asarray([[b, a - b] for a, b in pairs], np.float32)
    fun = library()
    outcome = np.empty((len(modal), len(pairs)), float)
    for market in np.unique(modal):
        users = np.flatnonzero(modal == market)
        cols = np.flatnonzero(city == market if restricted else city >= 0)
        ks = np.asarray([min(100, len(cols))], np.int32)
        means = np.ascontiguousarray(comp.means[:, cols])
        for start in range(0, len(users), 64):
            u = users[start : start + 64]
            ids = np.ix_(u, cols)
            positive = np.ascontiguousarray(comp.positive[ids])
            magnitude = np.ascontiguousarray(comp.magnitude[ids])
            e = np.ascontiguousarray(comp.counts[u] @ means)
            y = fold.y[u][:, cols].toarray().astype(np.int8)
            y[:, city[cols] != market] = 0
            y[fold.h[u][:, cols].nonzero()] = -2
            assert np.all((y == 1).sum(1) > 0)
            outcome[u, :] = rank_block(fun, positive, magnitude, e, y, coeff, ks)[:, :, 0, 0]
    return outcome


def run(stage):
    name = "yelp"
    city = cities()
    folder = ART / name
    fold, modal, meta = cohort(load_fold(folder, "val" if stage == "val" else "test"), city)
    write_rows(RESULTS / f"city-{stage}-cohort.csv", [meta])
    archived = [
        r
        for r in read_rows(RESULTS / "choices.csv")
        if r["dataset"] == "yelp"
        and r["density"] == "p01"
        and r["family"] in ("split", "tied", "background")
    ]
    if stage == "val":
        table = []
        for ridge in (32, 64, 128, 256, 512, 1024, 2048):
            with components(folder, "full", ridge, "p01", fold) as comp:
                grid = (-4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8)
                pairs = sorted(
                    set(product(grid, repeat=2))
                    | {(float(r["a"]), float(r["b"])) for r in archived if float(r["ridge"]) == ridge}
                )
                v = score(comp, fold, modal, city, pairs, True).mean(0)
                best = max(zip(pairs, v), key=lambda p: p[1])[0]
                tied = max([(p, s) for p, s in zip(pairs, v) if p[0] == p[1]], key=lambda p: p[1])[0][0]

                def neighbors(c):
                    step = 0.25 * max(1, abs(c))
                    return (c - step, c, c + step)

                extra = sorted(
                    (
                        set(product(neighbors(best[0]), neighbors(best[1])))
                        | {(c, c) for c in neighbors(tied)}
                    )
                    - set(pairs)
                )
                more = score(comp, fold, modal, city, extra, True).mean(0)
                table.extend(
                    {"ridge": ridge, "a": a, "b": b, "ndcg100": f"{s:.9f}"}
                    for (a, b), s in zip(pairs + extra, np.r_[v, more])
                )
        write_rows(RESULTS / "city-validation.csv", table)
        choices = []
        for family, eligible in [
            ("split", table),
            ("tied", [r for r in table if r["a"] == r["b"]]),
            ("background", [r for r in table if r["b"] == 0]),
        ]:
            choices.append(dict(family=family, **max(eligible, key=lambda r: float(r["ndcg100"]))))
        write_rows(RESULTS / "city-choices.csv", choices)
    else:
        choices = [dict(source="global", **r) for r in archived]
        choices += [dict(source="local", **r) for r in read_rows(RESULTS / "city-choices.csv")]
        events = {}
        for ridge, group in groupby(
            sorted(choices, key=lambda r: float(r["ridge"])), key=lambda r: float(r["ridge"])
        ):
            group = list(group)
            with components(folder, "full", ridge, "p01", fold) as comp:
                for pool, select in [("city", True), ("mapped", False)]:
                    pairs = [(float(r["a"]), float(r["b"])) for r in group]
                    v = score(comp, fold, modal, city, pairs, select)
                    for row, values in zip(group, v.T):
                        events[f"{row['source']}-{pool}-{row['family']}"] = values
        records = []
        for source in ("global", "local"):
            for pool in ("city", "mapped"):
                key = f"{source}-{pool}"
                for other in ("tied", "background"):
                    records.append(
                        dict(
                            selection=source,
                            candidates=pool,
                            comparison=f"split_minus_{other}",
                            **contrast(events[f"{key}-split"], events[f"{key}-{other}"]),
                        )
                    )
        global_delta = events["global-mapped-split"] - events["global-mapped-tied"]
        local_delta = events["global-city-split"] - events["global-city-tied"]
        records.append(
            dict(
                selection="global",
                candidates="paired pools",
                comparison="mapped_gain_minus_city_gain",
                **contrast(global_delta, local_delta),
            )
        )
        write_rows(RESULTS / "city-test.csv", records)
        np.savez_compressed(folder / "events-city.npz", **events)
    print("city", stage, meta, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["val", "test"])
    run(p.parse_args().stage)
