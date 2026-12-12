"""Post-assessment audit: regenerate sample membership, masks, angular distances and selected rows."""

import numpy as np
from assess import MEASURE, deployed, locked
from population import RESULT, WORK, original
from scipy import sparse
from split import profiles, training

# isort: split
from common import array_hash, digest, load, save_json
from independent_checks import ndcg
from study import write_rows

N = 128


def validate_users():
    x = sparse.load_npz(WORK / "nonoverlap.npz")
    prev = load(RESULT / "origin.json")
    assert (
        digest(WORK / "nonoverlap.npz") == prev["matrix"]
        and digest(WORK / "pairs.npz") == prev["locations"]
    )
    order = np.random.default_rng(258110).permutation(x.shape[0])
    n = len(order) // 4
    d, rest = order[:n], order[n:]
    with np.load(WORK / "pairs.npz") as f:
        users = f["users"]
        coords = f["coordinates"]
        venues = f["items"]
        time = f["timestamp"]
    assert np.intersect1d(original()[0], users).size == 0
    degree = x[d].getnnz(axis=0)
    ranks = np.argsort(np.random.default_rng(258111).permutation(x.shape[1]))
    top = ranks[np.argsort(-degree[ranks], kind="stable")[:38048]]
    cols = np.random.default_rng(258112).permutation(top)
    ref = load(RESULT / "split.json")["split"]
    assert array_hash(venues[cols]) == ref["catalog"] and array_hash(users[d]) == ref["dict_users"]
    # Independent first-dictionary-coordinate pass; keep only aggregate ambiguity counts.
    mapped = {j: t for t, j in enumerate(cols)}
    first = {}
    for u in d:
        for index in range(x.indptr[u], x.indptr[u + 1]):
            c = mapped.get(x.indices[index])
            if c is None:
                continue
            if c not in first or (time[index], index) < first[c]:
                first[c] = (time[index], index)
    independent = np.stack([coords[first[j][1]] for j in range(len(cols))])
    train, stored, _ = training()
    np.testing.assert_array_equal(independent, stored)
    subset = x[rest][:, cols].tocsr()
    subset.sort_indices()
    size = subset.getnnz(axis=1)
    fit = np.flatnonzero((size >= 2) & (size <= 6))
    assert not (subset[fit] != train).nnz
    eligible = np.random.default_rng(258121).permutation(np.flatnonzero(size >= 7))
    allocated = [users[d], users[rest[fit]]]
    for key, seed, rows in zip(
        ("screen", "validation", "test"), (258131, 258132, 258133), np.split(eligible, [512, 1024])
    ):
        target = users[rest[rows]]
        assert array_hash(target) == ref["groups"][key]["users"]
        allocated.append(target)
        f = profiles(key)
        profile = subset[rows]
        assert not (f.h + f.y != profile).nnz
        rng = np.random.default_rng(seed)
        for i, (a, b) in enumerate(zip(profile.indptr[:-1], profile.indptr[1:])):
            q = b - a
            ids = rng.choice(q, q - round(0.8 * q), replace=False)
            np.testing.assert_array_equal(np.sort(profile.indices[a:b][ids]), f.h.getrow(i).indices)
    distinct = np.concatenate(allocated)
    assert len(np.unique(distinct)) == len(distinct)
    return {
        "distinct_users": len(distinct),
        "all_reserved": len(eligible),
        "verified_allocations": True,
        "old_user_overlap": 0,
        "dictionary_coordinate_errors": 0,
    }


def area_oracle(f):
    # Evaluate the finite-stub formula for each history item, using an explicit dictionary
    # of area cross-counts accumulated one training row at a time.
    x, coords, region = training()
    freq = x.getnnz(axis=0).astype(float)
    rule = load(RESULT / "walk.json")
    a, b = rule["alpha"], rule["penalty"]
    area_mass = np.bincount(region, weights=freq)
    weight = load(RESULT / "distance.json")["winner"]["spec"]
    warm, g, mode, r, q = weight
    d = np.where(freq > 0, np.maximum(freq, 1) ** g, 0) if warm else (freq + 1) ** g
    visits = np.zeros((len(area_mass), len(area_mass)), float)
    for u, v in zip(x.indptr[:-1], x.indptr[1:]):
        groups = region[x.indices[u:v]]
        matrix = np.arange(v - u)
        source, target = np.nonzero(matrix[:, None] != matrix)
        np.add.at(visits, (groups[source], groups[target]), (v - u) ** -float(a))
    lat, lon = np.radians(coords).T
    result = []
    for i in range(N):
        ids = f.h.getrow(i).indices
        sums = np.zeros(len(freq))
        for source in ids:
            k = region[source]
            denominator = area_mass[k] * (area_mass[region] - (region == k))
            local = np.divide(
                visits[k, region], denominator, out=np.zeros_like(sums), where=denominator > 0
            )
            if freq[source] > 0:
                sums += freq[source] ** (1.0 - a) * local
        area = (sums * np.maximum(1, freq) ** (1.0 - b) * (freq > 0)).astype(
            np.float32
        ) / np.float32(rule["scale"])
        hav = np.square(np.sin(0.5 * (lat[None, :] - lat[ids, None]))) + np.cos(
            lat[None, :]
        ) * np.cos(lat[ids, None]) * np.square(np.sin(0.5 * (lon[None, :] - lon[ids, None])))
        km = 12742.0176 * np.arcsin(np.sqrt(hav.clip(0.0, 1.0)))
        v = (1 + km / r) ** (-q)
        geo = ((v.sum(0) if mode == "sum" else v.max(0)) * d).astype(np.float32)
        result.append((area, geo))
    for i, key in enumerate(("area", "distance")):
        actual = deployed(key).predict(f.h[:N], 100, raw=True)[-1]
        ref = np.stack([row[i] for row in result])
        eligible = np.isfinite(actual)
        np.testing.assert_allclose(actual[eligible], ref[eligible], atol=3e-6, rtol=5e-6)
        print(key, float(np.max(abs(actual[eligible] - ref[eligible]))), flush=True)


def audit():
    locked()
    user_check = validate_users()
    f = profiles("test")
    rows = []
    with np.load(WORK / "test-ndcg.npz") as reference:
        for label in MEASURE:
            ids, _, _, score = deployed(label).predict(f.h[:N], 500, True)
            np.testing.assert_array_equal(ids, np.argsort(-score, axis=1, kind="stable")[:, :500])
            actual = ndcg(f, ids)
            gap = actual - reference[label][:N]
            rows.append(
                {
                    "label": label,
                    "compared": N,
                    "different": int(np.sum(abs(gap[:, 1]) > 1e-12)),
                    "max_user_gap": np.max(abs(gap)),
                    "mean100": gap[:, 1].mean(),
                }
            )
    area_oracle(f)
    write_rows(RESULT / "audit.csv", rows)
    save_json(RESULT / "audit.json", user_check)
    print(user_check, max(abs(r["mean100"]) for r in rows))


if __name__ == "__main__":
    audit()
