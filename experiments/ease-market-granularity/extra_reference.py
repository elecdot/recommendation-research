"""Finite-precision sensitivity for rough external market estimates."""

import argparse

import numpy as np
from common import CACHE, OUT, digest, load, read, save_json
from external_fit import fetch, reference_table
from geo_cohorts import PLATFORMS, load_cohort, training
from references import classes, draw_fit, pool
from stability import profile_distance
from study import write_rows


def run(name):
    primary = load(OUT / name / "market.json")
    k = primary["length"]
    rows = read(OUT / name / "market-precision.csv")
    change = next(
        float(r["pooled_change"])
        for r in rows
        if r["statistic"] == "score" and int(r["length"]) == k
    )
    if change <= 0.10:
        print(name, "no extra bank required", change)
        return
    x, market = training(name)
    ref = CACHE / name / "reference-extra"
    records = []
    for i in range(16):
        records.append(draw_fit(x, market, ref, primary["study"] + 1000, i, k, "margins"))
        print(name, i, flush=True)
    groups = classes(x.getnnz(axis=0), market)[1]
    table = pool(ref, range(16), k, groups)
    np.save(ref / "pooled.npy", table)
    write_rows(OUT / name / "extra-fits.csv", records)
    first = reference_table(name, "market")
    h = load_cohort(name, "screen").h
    h = h[np.sort(np.random.default_rng(8745123).choice(h.shape[0], 128, False))]
    distance = profile_distance(x, market, h, fetch(name).maximum(0))
    result = {
        "length": k,
        "chains": 16,
        "table_sha256": digest(ref / "pooled.npy"),
        "gap_from_main": distance(first, table),
        "two_halves": distance(pool(ref, range(8), k, groups), pool(ref, range(8, 16), k, groups)),
    }
    save_json(OUT / name / "extra.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=PLATFORMS)
    run(parser.parse_args().name)
