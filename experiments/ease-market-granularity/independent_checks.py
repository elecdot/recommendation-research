"""Independent numerical and membership checks on a sealed run. No tuning or model updates."""

import argparse

import numpy as np
from common import KS, OUT, array_hash, load, new_fold, save_json
from context import TASKS, context
from geo_cohorts import read_first_visits
from native_scores import evaluation_rules
from readout import deployed, folder
from sealed import ROLES, open_role, verify
from study import write_rows
from supplement import CITY, CORRECTED, G

LIMIT = 128


def membership(name):
    """Re-derive the entire ID partition and individual masks without the split helper."""
    assert name in ("fsq", "bright")
    x = read_first_visits(name)
    split = load(OUT / name / "split.json")
    order = np.random.default_rng(874311).permutation(len(x.indptr) - 1)
    n = len(order) // 4
    d = order[:n]
    other = order[n:]
    assert array_hash(d) == split["dictionary_sha256"]
    degree = np.bincount(x[d].indices, minlength=x.shape[1])
    tie = np.random.default_rng(874312).permutation(len(degree))
    # Select by the same strict ordering but in two stable passes.
    cols = np.argsort(tie)
    cols = cols[np.argsort(-degree[cols], kind="stable")]
    cols = np.random.default_rng(874313).permutation(cols[: split["catalog_items"]])
    assert array_hash(cols) == split["catalog_sha256"]
    raw = x[other][:, cols].tocsr()
    raw.sort_indices()
    length = np.diff(raw.indptr)
    if name == "fsq":
        from common import yelp_train

        hist = np.bincount(np.diff(yelp_train()[0].indptr))
        train = np.concatenate(
            [
                np.random.default_rng(874400 + k).permutation(np.where(length == k)[0])[: hist[k]]
                for k in range(18, 30)
            ]
        )
        eligible = np.where(length > 29)[0]
        roles = ("screen", "validation", "test", "chronology", "suffix")
    else:
        train = np.flatnonzero((length > 1) & (length < 7))
        eligible = np.where(length > 6)[0]
        roles = ("screen", "validation", "test")
    test_order = np.random.default_rng(874501).permutation(eligible)
    assert array_hash(other[train].astype("<i8")) == split["groups"]["train"]["positions_sha256"]
    indices = [d, other[train]]
    cursor = 0
    checks = []
    for role in roles:
        slot = "unused" if role == "suffix" else role
        meta = split["groups"][slot]
        idx = test_order[cursor : cursor + meta["n"]]
        cursor += meta["n"]
        row_ids = other[idx]
        indices.append(row_ids)
        assert array_hash(row_ids.astype("<i8")) == meta["positions_sha256"]
        if role in ("screen", "validation"):
            from context import development

            fold = development(name, role)
        else:
            fold = open_role(name, role, True)
        profiles = raw[idx]
        observed = (fold.h + fold.y).tocsr()
        np.testing.assert_array_equal(observed.indptr, profiles.indptr)
        np.testing.assert_array_equal(observed.indices, profiles.indices)
        assert np.all(observed.data == 1)
        random = role != "chronology"
        if random:
            gen = np.random.default_rng(
                {"screen": 874511, "validation": 874512, "test": 874513, "suffix": 874514}[role]
            )
        crossed = 0
        max_len = 0
        for i, (a, b) in enumerate(zip(profiles.indptr[:-1], profiles.indptr[1:])):
            k = b - a
            max_len = max(max_len, k)
            keep = k - round(0.8 * k)
            items = profiles.indices[a:b]
            if random:
                chosen = gen.choice(k, keep, replace=False)
            else:
                seconds = profiles.data[a:b]
                by_time = np.lexsort((items, seconds))
                crossed += int(seconds[by_time[keep - 1]] == seconds[by_time[keep]])
                chosen = by_time[:keep]
            assert np.array_equal(
                fold.h.indices[fold.h.indptr[i] : fold.h.indptr[i + 1]], np.sort(items[chosen])
            )
        checks.append(
            {
                "role": role,
                "rows": len(idx),
                "history": fold.h.nnz,
                "targets": fold.y.nnz,
                "largest": int(max_len),
                "boundary_ties": crossed,
            }
        )
    all_rows = np.concatenate(indices)
    assert cursor == len(eligible) and np.unique(all_rows).size == all_rows.size
    save_json(
        OUT / name / "cohort-check.json",
        {
            "total_including_dictionary": len(all_rows),
            "test_pool": len(eligible),
            "distinct": len(np.unique(all_rows)),
            "checks": checks,
        },
    )
    print(name, checks, flush=True)


def ndcg(fold, ids):
    """Use explicit Python truth sets and logarithms for the first 128 fixed profiles."""
    values = []
    for u, ranking in enumerate(ids):
        assert len(set(ranking)) == max(KS)
        items = set(fold.y.getrow(u).indices)
        assert not items & set(fold.h.getrow(u).indices)
        assert not set(ranking) & set(fold.h.getrow(u).indices)
        row = []
        for k in KS:
            gain = sum(1 / np.log2(i + 2.0) for i, j in enumerate(ranking[:k]) if j in items)
            ideal = sum(1 / np.log2(i + 2.0) for i in range(min(k, len(items))))
            row.append(gain / ideal)
        values.append(row)
    return np.array(values)


def event_audit(name, role, fold, output):
    directory = folder(name, role)
    audit = directory / "sample-rankings"
    index = load(directory / "packed.json")["indices"]
    with np.load(directory / "packed-ndcg.npz") as data:
        for key in index:
            path = audit / (key.replace(":", "-") + ".npz")
            if not path.is_file():
                continue
            model = deployed(name, key)
            ids, _, _, raw = model.predict(fold.h, max(KS), True)
            with np.load(path) as f:
                np.testing.assert_array_equal(ids, f["ids"])
            assert np.isneginf(raw[fold.h.nonzero()]).all()
            exact = np.argsort(-raw, axis=1, kind="stable")[:, : max(KS)]
            np.testing.assert_array_equal(ids, exact)
            calc = ndcg(fold, ids)
            reference = data[key][:LIMIT]
            np.testing.assert_allclose(calc, reference, rtol=0, atol=1.0e-13)
            output.append(
                {
                    "implementation": "packed sort",
                    "arm": key,
                    "rows": len(ids),
                    "max_user_gap": np.max(abs(calc - reference)),
                    "mean_gap": (calc - reference)[:, 1].mean(),
                    "different": int(np.sum(abs(calc[:, 1] - reference[:, 1]) > 1e-12)),
                }
            )


def independently_grouped(sc, h, codes, exclude=False):
    """Build group-by-item contributions from sums over only groups touched in these profiles."""
    nitems = len(codes)
    d = sc.freq.astype(float)
    labels = codes[h.indices]
    pos = sc.positive.astype(bool)
    out = np.zeros(h.shape)
    penalty = np.zeros_like(out)
    for group in np.unique(labels[labels >= 0]):
        members = np.flatnonzero(codes == group)
        weights = d[members]
        target = np.asarray(sc.negative[members].T @ weights)
        denom = np.full(nitems, weights.sum())
        denom[members] -= weights
        if exclude:
            denom -= pos[members].T @ weights
        mean = np.divide(target, denom, out=np.zeros(nitems), where=denom > 0)
        count = h[:, members].getnnz(axis=1)
        out += count[:, None] * mean
        if exclude:
            penalty += (h[:, members] @ pos[members]).toarray() * mean
    return out, penalty


def exact_control(ctx, fold, role, output):
    h = fold.h
    sc = ctx.sc
    d = sc.freq
    warm = d > 0
    octaves = np.full(len(d), -1, dtype=int)
    octaves[warm] = np.floor(np.log2(d[warm])).astype(int)
    e, _ = independently_grouped(sc, h, octaves)
    ref = np.zeros(h.shape)
    for u, row in enumerate(h):
        for i in row.indices:
            if warm[i]:
                ref[u, warm] += ctx.degree[
                    np.searchsorted(sc.degree, d[i]), np.searchsorted(sc.degree, d[warm])
                ]
    p = (h.astype(float) @ sc.positive).toarray()
    m = (h.astype(float) @ sc.negative).toarray()
    a, c = ctx.background
    base = p + a * e + c * ref
    v = ctx.encoder.codes("visits-64")
    broad, remove = independently_grouped(sc, h, v, True)
    city, _ = independently_grouped(sc, h, ctx.encoder.codes("backoff"))
    q, _ = independently_grouped(sc, h, ctx.encoder.codes("exact"))
    slopes = evaluation_rules(ctx.name)
    arms = {"full": m, G: broad, CORRECTED: broad - remove, CITY: city, "group:exact": q}
    scores = {"background": base} | {k: base + slopes[k] * (v - ref) for k, v in arms.items()}
    scores["corrected_at_broadcast"] = base + slopes[G] * (broad - remove - ref)
    with np.load(folder(ctx.name, role) / "native-ndcg.npz") as official:
        for k, y in scores.items():
            key = "locked_correction" if k == "corrected_at_broadcast" else "ref_" + k
            y[h.nonzero()] = -np.inf
            ids = np.argsort(-y, axis=1, kind="stable")[:, : max(KS)]
            computed = ndcg(fold, ids)
            ref_score = official[key][:LIMIT]
            delta = computed - ref_score
            output.append(
                {
                    "implementation": "independent float64",
                    "arm": k,
                    "rows": len(ids),
                    "max_user_gap": np.max(abs(delta)),
                    "mean_gap": delta[:, 1].mean(),
                    "different": int(np.sum(abs(delta[:, 1]) > 1e-12)),
                }
            )
            # Inspect any material discrepancy explicitly rather than silently averaging it.
            if abs(delta[:, 1].mean()) > 0.0001:
                print("CHECK", ctx.name, role, key, output[-1], flush=True)


def audit(name):
    verify(name)
    ctx = context(name)
    for role in ROLES[name]:
        f = open_role(name, role, True)
        fold = new_fold(f.h[:LIMIT], f.y[:LIMIT])
        output = []
        event_audit(name, role, fold, output)
        if role != "suffix":
            exact_control(ctx, fold, role, output)
        target = OUT / "assessment" / f"{name}-{role}"
        target.mkdir(exist_ok=True, parents=True)
        write_rows(target / "audit.csv", output)
        print(name, role, "checked", len(output), "rankers", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("membership", "scores"))
    parser.add_argument("names", nargs="+", choices=TASKS)
    options = parser.parse_args()
    for n in options.names:
        (membership if options.operation == "membership" else audit)(n)
