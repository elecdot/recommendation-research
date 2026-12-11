"""Materialize or score the prespecified unused movie users only after the committed screen lock."""

import argparse
from zipfile import ZipFile

import numpy as np
from check_ranks import paired_difference
from margins import digest_matrix, split_profiles
from movie_confirmation import check_full_sort
from movie_density import (
    ARCHIVE,
    LEVELS,
    MOVIE_OUT,
    RESERVE_SEED,
    RESULTS,
    committed,
    digest,
    empirical_levels,
    read_json,
    read_training,
    stage_one_gate,
    value_hash,
    write_json,
)
from movie_density_fit import fingerprints
from movie_density_rank import CompactScores
from movie_profiles import OLD, digest_ids, profiles, unique_links, user_matrix
from nulls import CACHE
from pure_null import CUTOFFS
from ranking import Fold, Scorer
from scipy import sparse
from study import write_rows


def check_lock():
    stage_one_gate()
    path = RESULTS / "frozen.json"
    sha = committed(path)
    info = read_json(path)
    if not info["reference_gate_pass"]:
        raise ValueError(
            "Endpoint reference diagnostics did not pass; reserve remains closed"
        )
    if not info["endpoint_search_gate_pass"]:
        raise ValueError(
            "Endpoint screening slopes still miss the registered plateau; reserve remains closed"
        )
    assert (
        info["inputs"] == fingerprints() and info["reserve_mask_seed"] == RESERVE_SEED
    )
    assert set(info["levels"]) == set(LEVELS)
    for name, expected in info["outputs"].items():
        assert committed(RESULTS / name) == expected
    for name, spec in info["levels"].items():
        assert committed(RESULTS / f"grid-{name}.csv") == spec["grid_sha256"]
        if "tail_grid_sha256" in spec:
            assert (
                committed(RESULTS / f"tail-scores-{name}.csv")
                == spec["tail_grid_sha256"]
            )
        assert digest(ARCHIVE / "tables" / f"{name}.npy") == spec["table_sha256"]
    return info, sha


def prepare():
    _, lock_sha = check_lock()
    folder = ARCHIVE / "reserve"
    manifest = read_json(MOVIE_OUT / "split.json")
    reg = read_json(MOVIE_OUT / "unscored-cohort.json")
    new, old = CACHE / "ml-32m.zip", OLD.parent / "ml-20m.zip"
    assert digest(new) == manifest["source_32m_sha256"]
    assert (
        digest(old)
        == "96f243c338a8665f6bcc89c53edf6ee39162a846940de6b7c8c48aeada765ff3"
    )
    assert digest(OLD / "item-ids.npy") == manifest["catalog_sha256"]
    catalog = np.load(OLD / "item-ids.npy")
    col = {int(movie): i for i, movie in enumerate(catalog)}
    low, high = [], []
    with ZipFile(old) as za, ZipFile(new) as zb:
        links20, links32 = unique_links(za, "ml-20m"), unique_links(zb, "ml-32m")
        lookup = {
            links32[e]: col[m] for e, m in links20.items() if e in links32 and m in col
        }
        assert len(lookup) == manifest["uniquely_mapped_catalog_items"]
        with zb.open("ml-32m/ratings.csv") as ratings:
            for uid, _, _, items in profiles(ratings, lookup):
                if 18 <= len(items) <= 29:
                    low.append(uid)
                elif len(items) >= 30:
                    high.append((uid, np.asarray(items, dtype=np.int32)))
    train_ids = np.random.default_rng(3212101).permutation(np.asarray(low))[:13710]
    order = np.random.default_rng(3212102).permutation(len(high))
    ev_ids = np.array([uid for uid, _ in high])[order]
    start, stop = reg["start_inclusive"], reg["stop_exclusive"]
    nscreen = manifest["screen"]["users"]
    assert (
        stop == len(high) == reg["eligible_users"]
        and start == nscreen + manifest["final"]["users"]
    )
    assert digest_ids(train_ids) == manifest["user_id_hashes"]["train"]
    assert digest_ids(ev_ids[:nscreen]) == manifest["user_id_hashes"]["screen"]
    assert digest_ids(ev_ids[nscreen:start]) == manifest["user_id_hashes"]["final"]
    assert (
        digest_ids(ev_ids[start:stop]) == reg["id_sha256"]
        and len(ev_ids[start:stop]) == 7884
    )
    assert np.unique(np.r_[train_ids, ev_ids]).size == len(train_ids) + len(ev_ids)
    matrix = user_matrix([high[i] for i in order[start:stop]], len(catalog))
    length = matrix.getnnz(axis=1)
    h, y = split_profiles(
        matrix, length - np.rint(0.8 * length).astype(int), RESERVE_SEED
    )
    new_meta = {
        "selection_lock_sha256": lock_sha,
        "user_ids_sha256": reg["id_sha256"],
        "mask_seed": RESERVE_SEED,
        "users": h.shape[0],
        "history_edges": h.nnz,
        "target_edges": y.nnz,
        "history_sha256": digest_matrix(h),
        "target_sha256": digest_matrix(y),
    }
    meta_path = RESULTS / "reserve-split.json"
    if meta_path.exists() and read_json(meta_path) != new_meta:
        raise ValueError(
            "A different reserve split is already recorded; cannot replace it"
        )
    folder.mkdir(parents=True, exist_ok=True)
    sparse.save_npz(folder / "history.npz", h)
    sparse.save_npz(folder / "targets.npz", y)
    write_json(meta_path, new_meta)
    print("Verified and prepared registered reserve:", new_meta)


def reserve(lock_sha):
    split = read_json(RESULTS / "reserve-split.json")
    assert (
        split["selection_lock_sha256"] == lock_sha
        and split["mask_seed"] == RESERVE_SEED
    )
    assert (
        split["user_ids_sha256"]
        == read_json(MOVIE_OUT / "unscored-cohort.json")["id_sha256"]
    )
    h, y = (
        sparse.load_npz(ARCHIVE / "reserve" / f"{kind}.npz").tocsr()
        for kind in ("history", "targets")
    )
    assert (
        digest_matrix(h) == split["history_sha256"]
        and digest_matrix(y) == split["target_sha256"]
    )
    assert h.shape == y.shape and h.shape[0] == split["users"] == 7884
    assert h.multiply(y).nnz == 0 and np.all(h.data == 1) and np.all(y.data == 1)
    assert np.all(y.getnnz(axis=1) > 0)
    empty = sparse.csr_matrix(h.shape, dtype=np.float32)
    return Fold(h, y, empty, empty, np.arange(h.shape[0]))


def calibration(level):
    degree = level["choices"]["degree_null"]
    assert degree[2] == 0
    return (degree[0], level["scale"] * degree[1]), level["choices"][
        "plus_observed_residual"
    ][2]


def summarize(label, name, cutoffs, off, on):
    return [
        {
            "level": label,
            "contrast": name,
            "cutoff": k,
            "users": len(off),
            "off": off[:, j].mean(),
            "on": on[:, j].mean(),
            **paired_difference(on[:, j], off[:, j]),
        }
        for j, k in enumerate(cutoffs)
    ]


def interaction(low, high):
    """The off and on endpoint differences decompose the same-user primary contrast."""
    lo_off, lo_on = low
    hi_off, hi_on = high
    g_lo, g_hi = lo_on - lo_off, hi_on - hi_off
    shift_off, shift_on = lo_off - hi_off, lo_on - hi_on
    np.testing.assert_allclose(g_lo - g_hi, shift_on - shift_off, atol=8e-16, rtol=0)
    return {
        "low_gain_minus_high_gain": (g_hi, g_lo),
        "on_low_minus_high": (hi_on, lo_on),
        "off_low_minus_high": (hi_off, lo_off),
    }


def assess():
    locked, lock_sha = check_lock()
    train, bank = read_training()
    fold = reserve(lock_sha)
    levels = locked["levels"]
    rows, limit_rows, events, sorted_check = [], [], {}, {}
    for label, selected, _ in empirical_levels(
        bank, np.count_nonzero(train.getnnz(axis=0))
    ):
        print("Movie reserve scoring:", label, flush=True)
        spec = levels[label]
        sc = Scorer(train, selected)
        assert value_hash(sc.positive) == locked["positive_value_sha256"]
        assert value_hash(selected) == spec["bank_value_sha256"]
        table = np.load(ARCHIVE / "tables" / f"{label}.npy")
        assert np.isclose(sc.scale(table), spec["scale"], rtol=1e-12, atol=0)
        bg, beta = calibration(spec)
        nonzero = spec["choices"]["nonzero_challenger"]
        requests = {
            "off": (*bg, 0),
            "selected": (*bg, beta),
            "fixed175": (*bg, 1.75),
            "nonzero": (*bg, nonzero[2]),
            "direct_native": (*bg, spec["direct_native"]["beta"]),
        }
        if label in ("yelp", "movie"):
            for donor in ("yelp", "movie"):
                other_bg, other_beta = calibration(levels[donor])
                requests[f"{donor}_off"] = (*other_bg, 0)
                requests[f"{donor}_on"] = (*other_bg, other_beta)
        for cap, chosen in spec.get("tail_choices", {}).items():
            tail_bg, tail_b = calibration({"scale": spec["scale"], "choices": chosen})
            requests[f"tail{cap}_off"] = (*tail_bg, 0)
            requests[f"tail{cap}_on"] = (*tail_bg, tail_b)
        distinct = list(dict.fromkeys(requests.values()))
        raw = sc.evaluate(fold, table, 1.0, distinct, CUTOFFS, degree_centered=True)
        v = {name: raw[:, distinct.index(coord)] for name, coord in requests.items()}
        legacy = sc.evaluate(
            fold,
            table,
            spec["scale"],
            [
                spec["choices"]["degree_null"],
                spec["choices"]["plus_observed_residual"],
                nonzero,
            ],
            CUTOFFS,
        )
        np.testing.assert_allclose(
            legacy[:, 0].mean(0), v["off"].mean(0), atol=2e-6, rtol=0
        )
        contrasts = {
            "native_selected": (v["off"], v["selected"]),
            "fixed175": (v["off"], v["fixed175"]),
            "nominated_nonzero_beta": (v["off"], v["nonzero"]),
            "direct_native_beta": (v["off"], v["direct_native"]),
            "full_minus_degree": (legacy[:, 0], legacy[:, 1]),
            "nominated_nonzero_rule_minus_degree": (legacy[:, 0], legacy[:, 2]),
        }
        if label in ("yelp", "movie"):
            for donor in ("yelp", "movie"):
                contrasts[f"native_calibration_from_{donor}"] = (
                    v[f"{donor}_off"],
                    v[f"{donor}_on"],
                )
        for cap in spec.get("tail_choices", {}):
            contrasts[f"native_tail_{cap}"] = (v[f"tail{cap}_off"], v[f"tail{cap}_on"])
        for key, (off, on) in contrasts.items():
            rows.extend(summarize(label, key, CUTOFFS, off, on))
            events[f"{label}_{key}"] = np.stack((off, on))
        sorted_check[label] = {
            "selected": check_full_sort(
                sc, fold, table, bg, beta, contrasts["native_selected"]
            ),
            "fixed175": check_full_sort(
                sc, fold, table, bg, 1.75, contrasts["fixed175"]
            ),
        }
        limit_coords = {
            mode: [tuple(w[key]) for key in ("degree_null", "plus_observed_residual")]
            for mode, w in spec["limits"].items()
        }
        all_coords = list(
            dict.fromkeys(r for pair in limit_coords.values() for r in pair)
        )
        zero_events, _ = CompactScores(sc, fold, table, spec["scale"], 100).limits(
            all_coords, per_user=True
        )
        for i, mode in enumerate(("p0", "finite_ray_limit")):
            no, yes = (
                zero_events[i, all_coords.index(r)][:, None] for r in limit_coords[mode]
            )
            limit_rows.extend(
                summarize(label, mode + "_full_minus_degree", (100,), no, yes)
            )
            events[f"{label}_{mode}"] = np.stack((no, yes))
    endpoint = interaction(
        events["yelp_native_selected"], events["movie_native_selected"]
    )
    stats = [
        r
        for key, (off, on) in endpoint.items()
        for r in summarize("endpoints", key, CUTOFFS, off, on)
    ]
    for secondary in ("fixed175", "direct_native_beta"):
        for key, (off, on) in interaction(
            events["yelp_" + secondary], events["movie_" + secondary]
        ).items():
            stats.extend(
                summarize("endpoints", secondary + "_" + key, CUTOFFS, off, on)
            )
    if locked["all_density_tail_triggered"]:
        for cap in (256, 512):
            contrasts = interaction(
                events[f"yelp_native_tail_{cap}"], events[f"movie_native_tail_{cap}"]
            )
            for key, (off, on) in contrasts.items():
                stats.extend(
                    summarize("endpoints", f"tail{cap}_" + key, CUTOFFS, off, on)
                )
    write_rows(RESULTS / "reserve-results.csv", rows + limit_rows)
    write_rows(RESULTS / "endpoint-contrasts.csv", stats)
    path = ARCHIVE / "reserve-events.npz"
    np.savez_compressed(path, **events)
    cold = train.getnnz(axis=0) == 0
    write_json(
        RESULTS / "assessment.json",
        {
            "frozen_sha256": lock_sha,
            "events_sha256": digest(path),
            "reserve_split_sha256": digest(RESULTS / "reserve-split.json"),
            "cold_histories": fold.h[:, cold].nnz,
            "histories": fold.h.nnz,
            "cold_targets": fold.y[:, cold].nnz,
            "targets": fold.y.nnz,
            "stable_full_sort": sorted_check,
        },
    )
    print(
        [
            r
            for r in stats
            if r["contrast"] == "low_gain_minus_high_gain" and r["cutoff"] == 100
        ]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "assess"])
    (prepare if parser.parse_args().stage == "prepare" else assess)()
