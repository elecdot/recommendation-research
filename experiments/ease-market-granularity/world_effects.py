"""Read locked degree choices, then score paired market-only worlds and real development users."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from common import (
    KS,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    local_sources,
    read,
    save_arrays,
    save_json,
    yelp_train,
)
from metrics import binomial, paired, rank
from range_rank import components
from ranking import Scorer
from references import YELP_REF, classes, read_table
from study import write_rows
from tables import degree_reference, empirical_cell_mean, market_reference, source_mean
from worlds import (
    BANKS,
    RESULT,
    SIZE,
    WORK,
    checked_length,
    cohort,
    screen_sources,
    training,
)


def reference_inputs(sc, market):
    length = checked_length("training")
    n = market_reference(sc.freq, market, length)
    halves = [market_reference(sc.freq, market, length, tuple(range(i, i + 4))) for i in (0, 4)]
    q = source_mean(sc.negative, n.codes, np.ones_like(sc.freq))
    a = empirical_cell_mean(sc.negative, n.codes)
    return {"N": n, "A": a, "Q": q, "NA": halves[0], "NB": halves[1]}


def baseline(p, e, d, a, c, scale):
    return p + np.float32(a) * e + np.float32(c * scale) * d


def scores(sc, fold, name, record, refs, local):
    degree = degree_reference(sc, name)
    scale = record["scale"]
    np.testing.assert_allclose(scale, sc.scale(degree), rtol=1e-10)
    selection = record["selection"]["primary"]
    a, c, _ = selection["degree"]
    full_a, full_c, b = selection["full"]
    tail = record["selection"]["tail"]
    pilot = load(RESULT / "screen" / f"00-{name}.json")
    fixed = pilot["selection"]["primary"]["degree"]
    fixed_scale = pilot["scale"]
    offset = 0
    events = {}
    for p, e, z, r, labels, m, d in components(sc, fold, degree, scale):
        end = offset + len(p)
        h = fold.h[offset:end]
        # Build each market feature once per block. Aggregate before multiplying by beta.
        features = {k: v.score(h) for k, v in refs.items()} | {"M": m}

        bg = baseline(p, e, d, a, c, scale)
        old = baseline(p, e, d, *fixed[:2], fixed_scale)
        block = {
            "legacy_off": rank(p + np.float32(a) * e + np.float32(c) * z, labels),
            "full": rank(
                p + np.float32(full_a) * e + np.float32(full_c) * z + np.float32(b) * r, labels
            ),
        }
        for tag, base, beta in (
            ("transfer", bg, b),
            ("direct", bg, selection["direct"]),
            ("fixed", old, 1.75),
        ):
            block[tag + "_off"] = rank(base, labels)
            for key, feature in features.items():
                method = f"{tag}_{key}"
                if beta == 0:
                    block[method] = block[tag + "_off"]
                elif tag == "direct" and b == beta:
                    block[method] = block["transfer_" + key]
                else:
                    block[method] = rank(base + np.float32(beta) * (feature - d), labels)
        tail_bg = baseline(p, e, d, *tail["degree"][:2], scale)
        block["tail_off"] = rank(tail_bg, labels)
        block["tail_M"] = rank(tail_bg + np.float32(tail["full"][2]) * (m - d), labels)
        local_bg = baseline(p, e, d, *local["degree"][:2], scale)
        block["local_off"] = rank(local_bg, labels)
        for tag, beta in (("local_M", local["full"][2]), ("local_direct_M", local["direct"])):
            block[tag] = rank(local_bg + np.float32(beta) * (m - d), labels)
        for key, values in block.items():
            if key not in events:
                events[key] = np.empty((len(fold.sample), len(KS)))
            events[key][offset:end] = values
        offset = end
    assert offset == len(fold.sample)
    return events


def comparisons():
    pairs = [("full_vs_degree", "full", "legacy_off"), ("tail_M-D", "tail_M", "tail_off")]
    pairs.extend(
        [("local_M-D", "local_M", "local_off"), ("local_direct_M-D", "local_direct_M", "local_off")]
    )
    for tag in ("transfer", "direct", "fixed"):
        for left, right in (
            ("M", "D"),
            ("N", "D"),
            ("A", "N"),
            ("Q", "A"),
            ("M", "N"),
            ("M", "Q"),
            ("M", "NA"),
            ("M", "NB"),
            ("Q", "D"),
        ):
            pairs.append(
                (
                    f"{tag}_{left}-{right}",
                    f"{tag}_{left}",
                    f"{tag}_{'off' if right == 'D' else right}",
                )
            )
    return pairs


def run(world):
    lock = load(RESULT / "screen-lock.json")
    local = load(RESULT / "local-lock.json")
    assert local["screen_lock"] == digest(RESULT / "screen-lock.json")
    assert local["source"] == local_sources("local_search.py")
    assert lock["source"] == screen_sources() and lock["reference_fits"] == digest(
        OUT / "market-reference-fits.csv"
    )
    assert lock["training"] == digest(RESULT / "training.csv")
    assert lock["training_length"] == checked_length("training")
    assert lock["evaluation_length"] == checked_length("evaluation")
    sc = Scorer(*training(world))
    if world == 0:
        classes_used = classes(sc.freq, yelp_train()[1])[1]
        for row in read(OUT / "market-reference-fits.csv"):
            path = YELP_REF / f"{row['chain']}-{row['length']}.npz"
            assert row["table_sha256"] == array_hash(read_table(path, classes_used))
    refs = reference_inputs(sc, yelp_train()[1])
    fold = cohort(world, "assessment")
    details = {
        "world": world,
        **fold_hash(fold),
        "users": len(fold.sample),
        "inputs_count": fold.h.nnz,
        "targets_count": fold.y.nnz,
        "cold_targets": fold.y[:, sc.freq == 0].nnz,
        "screen_lock": digest(RESULT / "screen-lock.json"),
        "local_lock": digest(RESULT / "local-lock.json"),
    }
    for name in BANKS:
        path = RESULT / "screen" / f"{world:02d}-{name}.json"
        assert digest(path) == lock["screens"][path.name]
        record = load(path)
        assert record["empirical_sha256"] == array_hash(
            sc.negative.indptr, sc.negative.indices, sc.negative.data
        )
        assert record["table_sha256"] == array_hash(degree_reference(sc, name))
        refined = local["selection"][path.name]
        assert refined["scores_sha256"] == digest(WORK / str(world) / f"local-{name}.npz")
        events = scores(sc, fold, name, record, refs, refined)
        dest = WORK / str(world) / f"events-{name}.npz"
        save_arrays(dest, **events)
        details[name + "_events_sha256"] = digest(dest)
        if world == 0 and name == "pilot":
            delta = (events["transfer_M"] - events["transfer_off"])[:, 1].mean()
            np.testing.assert_allclose(delta, 0.003827133330914594, atol=2e-6, rtol=0)
    save_json(WORK / str(world) / "assessment.json", details)
    return details


def summarize():
    all_rows, details = [], []
    values = {}
    for world in range(SIZE + 1):
        folder = WORK / str(world)
        rec = load(folder / "assessment.json")
        assert rec["screen_lock"] == digest(RESULT / "screen-lock.json")
        assert rec["local_lock"] == digest(RESULT / "local-lock.json")
        details.append(rec)
        for name in BANKS:
            path = folder / f"events-{name}.npz"
            assert digest(path) == rec[name + "_events_sha256"]
            with np.load(path) as f:
                events = dict(f)
            assert all(v.shape == (1418, len(KS)) for v in events.values())
            for contrast, left, right in comparisons():
                for j, k in enumerate(KS):
                    score = paired(events[left][:, j], events[right][:, j])
                    values.setdefault((name, contrast, k), []).append(score["delta"])
                    all_rows.append(
                        {"world": world, "pool": name, "contrast": contrast, "k": k, **score}
                    )
    assert (
        len({r["inputs"] for r in details}) == SIZE + 1
        and len({r["targets"] for r in details}) == SIZE + 1
    )
    summary = []
    for (name, contrast, k), v in values.items():
        observed, sim = v[0], np.asarray(v[1:])
        alternatives = {}
        for label, cutoff in (("002", 0.002), ("prior", 0.003827133330914594)):
            counts = binomial(int((sim >= cutoff).sum()), len(sim))
            alternatives["above_" + label] = counts["hits"]
            alternatives.update(
                {
                    label + "_" + key: val
                    for key, val in counts.items()
                    if key not in ("hits", "trials")
                }
            )
        summary.append(
            {
                "pool": name,
                "contrast": contrast,
                "k": k,
                "observed": observed,
                "world_mean": float(sim.mean()),
                "median": float(np.median(sim)),
                "min": min(sim),
                "max": max(sim),
                "q05": float(np.quantile(sim, 0.05)),
                "q95": float(np.quantile(sim, 0.95)),
                "world_mean_lo": paired(sim)["lo"],
                "world_mean_hi": paired(sim)["hi"],
                **alternatives,
                **binomial(int((sim >= observed).sum()), len(sim)),
            }
        )
    write_rows(RESULT / "outcomes.csv", all_rows)
    write_rows(RESULT / "cohorts.csv", details)
    write_rows(RESULT / "recurrence.csv", summary)
    for row in summary:
        if (
            row["k"] == 100
            and row["pool"] == "pilot"
            and row["contrast"] in ("transfer_M-D", "direct_M-D", "fixed_M-N", "fixed_M-Q")
        ):
            print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--range", type=int, nargs=2, default=[0, SIZE])
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if args.summarize:
        summarize()
    else:
        with ProcessPoolExecutor(
            max_workers=args.workers, mp_context=get_context("spawn")
        ) as executor:
            futures = [executor.submit(run, w) for w in range(args.range[0], args.range[1] + 1)]
            for f in as_completed(futures):
                print("Scored", f.result()["world"], flush=True)
