"""Prospective sparse-location check. Verify the final candidates before building any test profiles."""

import argparse
import os
import subprocess

import numpy as np
from banks import context
from controls import PRUNING, packed, scores
from geo import bundle, configure, controls
from population import HERE, RESULT, WORK
from runtime import NAMES, Geo, arrays
from split import final, profiles

# isort: split
from common import KS, OUT, ROOT, digest, load, save_arrays, save_json
from inference import tests
from metrics import rank
from operating import score_positions
from sealed import verify
from serving import Runtime, pack_graph
from study import write_rows

LOCK = RESULT / "lock.json"
MEASURE = (
    *NAMES,
    "direct",
    "walk_hard_centered",
    "walk_static_centered",
    "walk_all_centered",
    "ease_hard_centered",
    "own_tuned",
    "F",
    "G",
    *PRUNING,
)
PAIRS = (
    ("V vs W", "area", "direct"),
    ("V vs feedback", "area", "walk_hard_centered"),
    ("V vs tuned EASE", "area", "own_tuned"),
    ("V vs regional popularity", "area", "regional"),
    ("V vs geodesic", "area", "distance"),
    ("V vs within area only", "area", "same_only"),
    ("V addition vs W", "mix_area", "direct"),
    ("V addition vs feedback", "mix_area", "walk_hard_centered"),
    ("V addition vs regional combination", "mix_area", "mix_regional"),
    ("V addition vs geodesic combination", "mix_area", "mix_distance"),
    ("F vs B", "F", "B"),
    ("calibrated G vs F", "G", "F"),
    ("Flattening S vs M", "S", "F"),
    ("Redistribution C vs S", "C", "S"),
    ("Broadcast vs C at common b", "common_G", "C"),
    ("H vs M", "H", "F"),
)
assert len(PAIRS) == 16
SUPPLEMENT = (
    ("Full vs row quarter", "F", PRUNING[0]),
    ("Full vs row eighth", "F", PRUNING[1]),
    ("Full vs global quarter", "F", PRUNING[2]),
    ("Full vs global eighth", "F", PRUNING[3]),
    ("Rows vs global quarter", PRUNING[0], PRUNING[2]),
    ("Rows vs global eighth", PRUNING[1], PRUNING[3]),
)


def models(name):
    return WORK / "packed" / (name + ".npz")


def build(ctx, b, label):
    if label in NAMES:
        return Geo(arrays(b, label))
    if label == "direct":
        return Runtime(pack_graph(b.raw))
    return Runtime(packed(ctx, b, label))


def deployed(label):
    file = models(label)
    assert digest(file) == load(LOCK)["models"][label]
    return (Geo if label in NAMES else Runtime).read(file)


def paths():
    files = [f for f in HERE.glob("*") if f.suffix in (".md", ".py", ".cpp")]
    files += [HERE.parent / f for f in ("area_screen.py", "joint_support.py")]
    files += [
        k
        for k in RESULT.rglob("*")
        if k.is_file() and k.name != "lock.json" and k.suffix in (".csv", ".json")
    ]
    return {str(k.relative_to(ROOT)): digest(k) for k in sorted(files)}


def full(ctx, b, fold):
    values = scores(ctx, b, fold)
    values.update(controls(b, fold))
    assert all(
        arr.shape == (len(fold.sample), 3) and np.all(np.isfinite(arr)) for arr in values.values()
    )
    return values


def seal():
    assert not (WORK / "test-y.npz").exists()
    verify("fsq")
    b = configure(bundle())
    f = profiles("validation")
    ctx = context()
    outcomes = full(ctx, b, f)
    test_choices = load(RESULT / "conditional.json")["choices"]
    from supplement import G

    for k, spec in (("G", G), ("F", "full")):
        np.testing.assert_allclose(
            test_choices[spec]["winner"]["validation"], outcomes[k][:, 1].mean(), rtol=0, atol=2e-7
        )
    for name, row in load(RESULT / "ease.json").items():
        np.testing.assert_allclose(
            row["validation"], outcomes["own_" + name][:, 1].mean(), rtol=0, atol=2e-6
        )
    for key in ("ease", "walk"):
        for label, row in load(RESULT / f"{key}-paths.json").items():
            np.testing.assert_allclose(
                row["validation"], outcomes[label][:, 1].mean(), rtol=0, atol=2e-6
            )
    records = []
    signatures = {}
    for tag in MEASURE:
        obj = build(ctx, b, tag)
        path = models(tag)
        obj.save(path)
        item = (Geo if tag in NAMES else Runtime).read(path)
        ids, _, workspace, _ = item.predict(f.h, max(KS))
        sample = f.h[:24]
        subset, _, _, values = item.predict(sample, max(KS), raw=True)
        np.testing.assert_array_equal(subset, ids[:24])
        np.testing.assert_array_equal(
            subset, np.argsort(-values, axis=1, kind="stable")[:, : max(KS)]
        )
        actual = score_positions(ids, f, KS)[0]
        gap = actual - outcomes[tag]
        records.append(
            {
                "label": tag,
                "payload": item.payload(),
                "stored_bytes": path.stat().st_size,
                "workspace": int(workspace),
                "validation": actual[:, 1].mean(),
                "native": outcomes[tag][:, 1].mean(),
                "difference": gap[:, 1].mean(),
                "max_gap": abs(gap[:, 1]).max(),
            }
        )
        print(tag, records[-1]["payload"], records[-1]["difference"], flush=True)
        assert abs(gap[:, 1].mean()) < 0.0001
        signatures[tag] = digest(path)
    write_rows(RESULT / "prices.csv", records)
    save_json(RESULT / "validated.json", {k: r.mean(0).tolist() for k, r in outcomes.items()})
    assert all(lhs in outcomes and rhs in outcomes for _, lhs, rhs in PAIRS)
    record = {
        "sources": paths(),
        "models": signatures,
        "original": digest(OUT / "fsq/pre-assessment.json"),
        "roster": sorted(outcomes),
        "questions": PAIRS + SUPPLEMENT,
        "binary": digest(WORK / "train.npz"),
        "catalog": digest(WORK / "geo.npz"),
    }
    save_json(LOCK, record)
    print("Frozen", len(outcomes), len(signatures), digest(LOCK), flush=True)


def locked():
    verify("fsq")
    record = load(LOCK)
    assert record["original"] == digest(OUT / "fsq/pre-assessment.json")
    assert (
        subprocess.check_output(["git", "show", "HEAD:" + str(LOCK.relative_to(ROOT))], cwd=ROOT)
        == LOCK.read_bytes()
    )
    for k, v in record["sources"].items():
        assert digest(ROOT / k) == v, k
    for k, v in record["models"].items():
        assert digest(models(k)) == v
    assert (
        digest(WORK / "train.npz") == record["binary"]
        and digest(WORK / "geo.npz") == record["catalog"]
    )
    assert list(map(tuple, record["questions"])) == list(PAIRS + SUPPLEMENT)
    return record


def validation_cost():
    locked()
    core = load(OUT / "timing/machine.json")["affinity"]
    os.sched_setaffinity(0, {core})
    assert os.environ.get("OMP_NUM_THREADS") == os.environ.get("OPENBLAS_NUM_THREADS") == "1"
    h = profiles("validation").h
    collection = {k: deployed(k) for k in MEASURE}
    for model in collection.values():
        model.predict(h, 100)
    order = np.random.default_rng(991238)
    times = {k: [] for k in MEASURE}
    for _ in range(9):
        index = order.permutation(h.shape[0])
        x = h[index]
        for k in order.permutation(MEASURE):
            collection[k].predict(x[:16], 100)
            _ids, t, _, _ = collection[k].predict(x, 100)
            times[k].append(t[np.argsort(index)])
    table = []
    for key, raw in times.items():
        v = np.stack(raw)
        table.append(
            {
                "model": key,
                "payload": collection[key].payload(),
                "mean_us": v.mean(),
                "median_us": np.median(v),
                "p95_us": np.quantile(v, 0.95),
                "rounds": len(v),
                "users": len(h.indptr) - 1,
                "min_mean": v.mean(1).min(),
                "max_mean": v.mean(1).max(),
            }
        )
    write_rows(RESULT / "cpu.csv", table)
    save_arrays(WORK / "latency.npz", **{k: np.stack(v) for k, v in times.items()})


def operating(f, values, d):
    entries = []
    warm_results = {}
    warm = d > 0
    h_warm = f.h[:, warm].getnnz(axis=1) > 0
    t_warm = f.y[:, warm].getnnz(axis=1) > 0
    profile = []
    for k in MEASURE:
        op = deployed(k)
        warm_rows = []
        ids = []
        for a in range(0, len(f.sample), 48):
            end = min(a + 48, len(f.sample))
            top, _, _, actual = op.predict(f.h[a:end], max(KS), raw=True)
            ids.append(top)
            if a == 0:
                np.testing.assert_array_equal(
                    top, np.argsort(-actual, axis=1, kind="stable")[:, : max(KS)]
                )
            y = f.labels(a, end)
            assert np.array_equal(np.isneginf(actual), y == -2)
            # The verification kernel takes the eligibility mask separately.
            actual[y == -2] = 0.0
            y[:, ~warm] = -2
            keep = t_warm[a:end]
            if keep.any():
                warm_rows.append(
                    rank(actual[keep][:, warm], np.ascontiguousarray(y[keep][:, warm]), KS)
                )
        ids = np.concatenate(ids)
        scores, recall = score_positions(ids, f, KS)
        on_warm = np.concatenate(warm_rows)
        warm_results[k] = on_warm
        for j, cutoff in enumerate(KS):
            entries.append(
                {
                    "arm": k,
                    "k": cutoff,
                    "ndcg": scores[:, j].mean(),
                    "recall": recall[:, j].mean(),
                    "warm_ndcg": on_warm[:, j].mean(),
                    "warm_profiles": int(t_warm.sum()),
                    "mean_gap": (scores[:, j] - values[k][:, j]).mean(),
                    "max_user_gap": np.max(abs(scores[:, j] - values[k][:, j])),
                    "cold_slots": np.mean(~warm[ids[:, :cutoff]]),
                    "item_coverage": np.unique(ids[:, :cutoff]).size / len(d),
                }
            )
        for group, mask in (
            ("all", np.ones(len(f.sample), bool)),
            ("any warm input", h_warm),
            ("only cold inputs", ~h_warm),
            ("all inputs warm", f.h[:, ~warm].getnnz(axis=1) == 0),
        ):
            if mask.sum():
                profile.append(
                    {
                        "arm": k,
                        "profiles": group,
                        "n": int(mask.sum()),
                        "ndcg": scores[mask, 1].mean(),
                        "recall": recall[mask, 1].mean(),
                    }
                )
    write_rows(RESULT / "deployed.csv", entries)
    write_rows(RESULT / "profiles.csv", profile)
    eligible = [(label, a, b) for label, a, b in PAIRS if a in warm_results and b in warm_results]
    write_rows(RESULT / "warm-pairs.csv", tests(warm_results, eligible, [16], False))
    return entries


def assess():
    lock = locked()
    f = profiles("test") if (RESULT / "test-cohort.json").exists() else final()
    assert len(f.sample) == 3742
    b = configure(bundle())
    ctx = context()
    values = full(ctx, b, f)
    assert sorted(values) == lock["roster"]
    save_arrays(WORK / "test-ndcg.npz", **values)
    details = tests(values, PAIRS, [16, 22])
    write_rows(RESULT / "results.csv", details)
    write_rows(RESULT / "pruning.csv", tests(values, SUPPLEMENT, [6, 22]))
    write_rows(
        RESULT / "scores.csv",
        [
            {
                "model": k,
                "k": cutoff,
                "ndcg": v[:, j].mean(),
                "se": v[:, j].std(ddof=1) / np.sqrt(len(v)),
            }
            for k, v in values.items()
            for j, cutoff in enumerate(KS)
        ],
    )
    extra = [
        ("H minus G", "H", "common_G"),
        ("full vs calibrated EASE", "F", "own_tuned"),
        ("geographic broadcast", "geographic", "F"),
        ("area vs placebo", "area", "permuted"),
        ("fine vs area", "fine", "area"),
        ("coarse vs area", "coarse", "area"),
        ("static vs W", "walk_static_centered", "direct"),
        ("static vs area", "walk_static_centered", "area"),
        ("distance addition vs distance", "mix_distance", "distance"),
        ("distance vs W", "distance", "direct"),
    ]
    write_rows(RESULT / "extra-pairs.csv", tests(values, extra, [len(extra)], False))
    operating(f, values, b.d)
    cold = b.d == 0
    save_json(
        RESULT / "assessed.json",
        {
            "lock": digest(LOCK),
            "score_archive": digest(WORK / "test-ndcg.npz"),
            "truth": digest(RESULT / "test-cohort.json"),
            "cold_inputs": f.h[:, cold].nnz,
            "cold_targets": f.y[:, cold].nnz,
            "all_cold": int(np.sum(f.h[:, ~cold].getnnz(axis=1) == 0)),
        },
    )
    print([(r["id"], round(r["delta"], 6)) for r in details], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("job", choices=("seal", "assess", "time"))
    args = p.parse_args()
    {"seal": seal, "assess": assess, "time": validation_cost}[args.job]()
