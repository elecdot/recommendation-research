"""Cross-check an isolated rebuild with the published data, choices and score estimates."""

import argparse
import csv
import gzip
import json
from hashlib import sha256
from math import isfinite
from pathlib import Path

from reproduce import ART, MARKER, PATH, ROOT


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def load(p):
    return json.loads(p.read_text())


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def grid_records(p):
    with gzip.open(p, "rt") as f:
        data = {}
        for line in f:
            name, h, doc = json.loads(line)
            serialized = (
                json.dumps(doc, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
            ).encode()
            assert h == sha256(serialized).hexdigest() and name not in data
            data[name] = doc
    return data


def grid_changes(a, b):
    """Compare every untimed log and each recorded validation, screen and pooled mean."""

    def untimed(x):
        return {k: v for k, v in x.items() if k not in ("compile_seconds", "construction_seconds")}

    def scores(x, path=()):
        if isinstance(x, list):
            for i, r in enumerate(x):
                yield from scores(r, path + (i,))
        elif isinstance(x, dict):
            for k, r in x.items():
                if k in ("screen", "validation", "pooled") and isinstance(r, (float, int)):
                    yield path + (k,), r
                else:
                    yield from scores(r, path + (k,))

    assert a.keys() == b.keys()
    diffs = []
    same = 0
    for name in a:
        same += untimed(a[name]) == untimed(b[name])
        left, right = dict(scores(a[name])), dict(scores(b[name]))
        assert left.keys() == right.keys(), name
        diffs.extend(abs(left[k] - right[k]) for k in left)
    assert diffs and all(map(isfinite, diffs))
    return len(a), same, len(diffs), diffs.count(0.0), max(diffs)


def keyed(p, keys):
    rows = read(p)
    data = {tuple(row[k] for k in keys.split()): row for row in rows}
    assert len(rows) == len(data), (p, keys)
    return data


def tables(src):
    specs = [
        ("results/development/attribution.csv", "switch game factor k", "delta"),
        ("results/development/edge-inventory.csv", "endpoints", "edges eligible_l1_share"),
        (
            "results/development/label-projection.csv",
            "replicate table",
            "selected_gain frozen_gain",
        ),
        ("results/development/paths.csv", "game path component", "delta"),
        ("results/development/mapped.csv", "population k added reference", "delta"),
        (
            "results/development/market-placebos.csv",
            "kind replicate",
            "mapped_mix market_sequence within_market unknown_order",
        ),
        (
            "results/development/identity-exposure.csv",
            "method",
            "source_share_singleton mass_singleton",
        ),
        (
            "results/development/branch-0-59.csv",
            "number feature",
            "incremental_bytes best_beta ndcg100",
        ),
        (
            "results/development/orthogonal.csv",
            "",
            "matrix cell candidate_identity source_identity",
        ),
        ("results/development/screen-replacements.csv", "method beta", "screen100 gain"),
        ("results/worlds/winners.csv", "world pool rule", "a c beta direct_beta full_a full_c"),
        ("results/worlds/outcomes.csv", "world pool contrast k", "delta"),
        ("results/worlds/recurrence.csv", "pool contrast k", "observed world_mean hits"),
        (
            "results/worlds/cross.csv",
            "world fit_evaluation",
            "observed market_mean independent_donor exact_group_gated exact_group swapped_M",
        ),
        ("results/worlds/cross-mean.csv", "contrast", "delta"),
        ("results/resolution/draws.csv", "world contrast ties component", "delta"),
        ("results/resolution/real.csv", "contrast ties component", "delta"),
        ("results/resolution/frequencies.csv", "bank contrast", "real mean hits"),
        ("fragment/results/test-primary.csv", "name", "delta lo16 hi16"),
        ("fragment/results/test-scores.csv", "block arm score", "mean"),
        ("fragment/results/test-sensitivity.csv", "variant term", "delta"),
        ("fragment/results/labels.csv", "arm depth lhs rhs", "delta"),
        ("fragment/results/reward.csv", "dataset metric lhs rhs", "delta"),
        ("transfer/results/results.csv", "id", "delta lo_16 hi_16"),
        ("transfer/results/pruning.csv", "id", "delta lo_22 hi_22"),
        ("transfer/results/scores.csv", "model k", "ndcg"),
        ("transfer/results/deployed.csv", "arm k", "ndcg recall warm_ndcg"),
        ("transfer/results/prices.csv", "label", "validation payload workspace"),
        ("transfer/results/warm-pairs.csv", "id", "delta"),
        ("transfer/results/extra-pairs.csv", "id", "delta"),
    ]
    for name in ("fsq", "bright", "yelp"):
        specs.extend(
            [
                (f"results/{name}/selection.csv", "family feature anchor", "b pooled"),
                (f"results/{name}/two-sides.csv", "groups_key method", "b pooled"),
                (f"results/{name}/matched-pivots.csv", "ridge mode depth arm", "lambda nu pooled"),
                (f"results/{name}/incidence.csv", "label", "size scratch_bytes incidence"),
                (f"results/{name}/score-audit.csv", "label", "native packed"),
                (f"results/{name}/stress.csv", "arm role", "pooled"),
                (f"results/{name}/exclusion.csv", "", "positive negative excluded_both_tight"),
                (
                    f"results/{name}/coefficient-error.csv",
                    "",
                    "ordinary_sse broadcast_sse corrected_sse",
                ),
                (
                    f"results/{name}/identity.csv",
                    "groups reuse_positive",
                    "classes mass_one mass_eff_lt8",
                ),
                (
                    f"results/{name}/propagation.csv",
                    "operator mode count choice",
                    "lambda nu pooled",
                ),
            ]
        )
    for root in (*sorted((src / "results/assessment").iterdir()), src / "transfer/results"):
        for f, keys, cols in (
            ("conditional", "id", "delta"),
            ("propagation", "id", "delta lo_37 hi_37"),
            ("scores", "model k", "ndcg"),
            ("support", "lhs rhs", "delta"),
            ("popularity", "model", "item_recall"),
            ("crossed-order", "group lhs rhs term", "delta"),
            ("within-auc", "group controls lhs rhs", "delta"),
            ("reward", "dataset metric lhs rhs", "delta"),
            ("review-controls", "lhs rhs", "delta"),
            ("walk-retention", "lhs rhs k", "delta"),
            ("extended-pairs", "lhs rhs k", "delta"),
            ("ranking-change", "label", "any_order any_set"),
            ("spatial-followup", "model k", "ndcg recall"),
            ("spatial-additions", "lhs rhs", "delta lo_84 hi_84"),
            ("spatial-count", "lhs rhs", "delta lo_48 hi_48"),
            ("spatial-depth", "arm k", "ndcg recall"),
            ("spatial-reach-36", "addition reach", "delta"),
        ):
            path = root / (f + ".csv")
            if path.is_file() and not (root.name == "results" and f == "scores"):
                specs.append((str(path.relative_to(src)), keys, cols))
    return specs


def compare(replay, final):
    clone = Path(replay).resolve()
    marker = load(clone / MARKER.relative_to(ROOT))
    assert marker["clone"] == str(clone) and marker["source"] == str(ROOT)
    src = ROOT / PATH
    dest = clone / PATH
    results = []

    def record(stage, component, quantity, n, same, delta=None):
        results.append(
            {
                "stage": stage,
                "file": component,
                "quantity": quantity,
                "entries": n,
                "identical": same,
                "max_abs_change": delta,
            }
        )

    def present(path):
        if final:
            assert (dest / path).is_file(), path
        return (dest / path).is_file()

    for name in (
        "results/bright/split.json",
        "results/fsq/split.json",
        "transfer/results/split.json",
        "fragment/results/split.json",
        "results/market-reference-fits.csv",
        "results/resolution/worlds.csv",
        "results/worlds/screen/00-pilot.json",
        "results/worlds/screen/00-margins.json",
    ):
        if not present(name):
            continue
        ok = sha(src / name) == sha(dest / name)
        record("scope", name, "bytes", 1, int(ok))
    for name, attrs in (
        ("fragment/results/test.json", "users history target storage"),
        ("transfer/results/test-cohort.json", "history target"),
        ("transfer/results/assessed.json", "score_archive"),
        ("fragment/results/lock.json", "choices models"),
        ("transfer/results/lock.json", "roster questions binary catalog models"),
    ):
        if not present(name):
            continue
        ref, new = load(src / name), load(dest / name)
        for field in attrs.split():
            a, b = ref[field], new[field]
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                record("lock", name, field, len(a), sum(v == b[k] for k, v in a.items()))
            else:
                record(
                    "lock"
                    if "lock.json" in name
                    else "mask"
                    if field != "score_archive"
                    else "records",
                    name,
                    field,
                    1,
                    int(a == b),
                )
    choices = "fragment/results/lock.json"
    if present(choices):
        files = sorted(load(src / choices)["choices"])
        for attribute in ("rules", "outcomes", "avg"):
            rows = [Path("fragment/results/choices") / f for f in files]
            same = sum(load(src / f)[attribute] == load(dest / f)[attribute] for f in rows)
            record("development", choices, attribute, len(rows), same)
    screen = "results/worlds/screen-lock.json"
    if present(screen):
        ref, new = load(src / screen), load(dest / screen)
        assert ref["screens"].keys() == new["screens"].keys()
        for key in ("selection", "scores_sha256"):
            names = [Path("results/worlds/screen") / p for p in ref["screens"]]
            record(
                "screens",
                screen,
                key,
                len(names),
                sum(load(src / p)[key] == load(dest / p)[key] for p in names),
            )
    local = "results/worlds/local-lock.json"
    if present(local):
        first, second = (load(place / local)["selection"] for place in (src, dest))
        assert first.keys() == second.keys()
        for field in ("degree", "full", "direct"):
            record(
                "screens",
                local,
                field,
                len(first),
                sum(first[k][field] == second[k][field] for k in first),
            )
    for filename, ids, attrs in (
        ("results/worlds/training.csv", "world", "graph_sha256 bank_sha256"),
        ("results/resolution/assessments.csv", "world", "inputs targets scores"),
    ):
        if not present(filename):
            continue
        a, b = keyed(src / filename, ids), keyed(dest / filename, ids)
        assert a.keys() == b.keys()
        for key in attrs.split():
            record("worlds", filename, key, len(a), sum(a[x][key] == b[x][key] for x in a))
    for tag in ("bright", "fsq", "yelp"):
        folder = Path("results") / tag
        row_file = folder / "models.csv"
        file = folder / "recovery.json"
        if present(file):
            old, new = (load(p / file) for p in (src, dest))
            for method in ("first", "fit"):
                record(
                    "build",
                    str(file),
                    method + " array and support metrics",
                    1,
                    int(old[method] == new[method]),
                )
        paths = [folder / "dense" / f"ridge-{r}.csv" for r in (64, 128, 256, 512, 1024, 2048)]
        if all(present(q) for q in paths):
            record(
                "development",
                str(folder / "dense"),
                "dense candidate tables",
                len(paths),
                sum(sha(src / q) == sha(dest / q) for q in paths),
            )
        if present(row_file):
            base, new = keyed(src / row_file, "label"), keyed(dest / row_file, "label")
            assert base.keys() == new.keys()
            for kind in ("payload_bytes", "file_sha256", "valid_ndcg100"):
                size = len(base)
                same = sum(base[k][kind] == new[k][kind] for k in base)
                d = (
                    max(abs(float(base[k][kind]) - float(new[k][kind])) for k in base)
                    if kind != "file_sha256"
                    else None
                )
                record("build", str(row_file), kind, size, same, d)
            old = clone / ART.relative_to(ROOT) / "two-thread" / tag / PATH / row_file
            if old.exists():
                first = keyed(old, "label")
                for kind in ("payload_bytes", "file_sha256", "valid_ndcg100"):
                    same = sum(base[k][kind] == first[k][kind] for k in base)
                    d = (
                        max(abs(float(base[k][kind]) - float(first[k][kind])) for k in base)
                        if kind != "file_sha256"
                        else None
                    )
                    record("sensitivity", str(row_file), "two_thread_" + kind, len(base), same, d)
        for rel in ("conditioned.json", "dense/chosen.json"):
            if not present(folder / rel):
                continue
            a, b = (load(p / folder / rel) for p in (src, dest))
            if rel == "conditioned.json":
                assert a["folds"] == b["folds"]
                a, b = a["choices"], b["choices"]
                _total, _eq, cnt, matched, peak = grid_changes(a, b)
                record(
                    "development", str(folder / rel), "recorded metric fields", cnt, matched, peak
                )
                a, b = ({k: q["winner"] for k, q in x.items()} for x in (a, b))
            assert a.keys() == b.keys()
            record(
                "development",
                str(folder / rel),
                "selected rules and scores",
                len(a),
                sum(a[k] == b[k] for k in a),
            )
        logs = folder / "development.jsonl.gz"
        first_pass = clone / ART.relative_to(ROOT) / "calibration-sensitivity" / tag
        if present(logs) or (first_pass / "ready").is_file():
            public = grid_records(src / logs)
            if (dest / logs).is_file():
                replica = grid_records(dest / logs)
                n, q, m, k, d = grid_changes(public, replica)
                record("development", str(logs), "records excluding durations", n, q)
                record("development", str(logs), "recorded metric fields", m, k, d)
            if (first_pass / "ready").is_file():
                old = {str(p.relative_to(first_pass)): load(p) for p in first_pass.rglob("*.json")}
                n, q, m, k, d = grid_changes({p: public[p] for p in old}, old)
                record(
                    "sensitivity",
                    str(logs),
                    "earlier calibration records excluding durations",
                    n,
                    q,
                )
                record("sensitivity", str(logs), "earlier recorded metric fields", m, k, d)
        path = folder / "pre-assessment.json"
        if present(path):
            orig, new = load(src / path), load(dest / path)
            for field in (
                "training",
                "labels",
                "arms",
                "contrasts",
                "nominees",
                "roles",
                "ks",
                "grid_logs",
            ):
                stage = "timed_log_hash" if field == "grid_logs" else "lock"
                record(stage, str(path), field, 1, int(orig[field] == new[field]))
        for role in {"bright": ["test"], "fsq": ["test", "chronology", "suffix"], "yelp": []}[tag]:
            file = folder / (role + "-cohort.json")
            if present(file):
                old, new = load(src / file), load(dest / file)
                record(
                    "mask",
                    str(file),
                    "binary matrices",
                    2,
                    sum(a == b for a, b in zip(old["binary"], new["binary"])),
                )
    for tag in ("fsq-test", "fsq-chronology", "fsq-suffix", "yelp-development", "bright-test"):
        folder = Path("results/assessment") / tag
        if present(folder / "manifest.json"):
            old, new = (load(loc / folder / "manifest.json") for loc in (src, dest))
            x, y = ({q["part"]: q for q in outcome["records"]} for outcome in (old, new))
            assert x.keys() == y.keys()
            assert x["packed"]["indices"].keys() == y["packed"]["indices"].keys()
            hashes = x["packed"]["indices"]
            record(
                "lists",
                str(folder),
                "top 500 IDs",
                len(hashes),
                sum(v == y["packed"]["indices"][k] for k, v in hashes.items()),
            )
            values = {(p, k): v for p, f in x.items() for k, v in f["files"].items()}
            second = {(p, k): v for p, f in y.items() for k, v in f["files"].items()}
            assert values.keys() == second.keys()
            record(
                "records",
                str(folder),
                "event hashes",
                len(values),
                sum(v == second[k] for k, v in values.items()),
            )
    for path, keys, numbers in tables(src):
        if not present(path):
            continue
        original, replica = keyed(src / path, keys), keyed(dest / path, keys)
        assert original.keys() == replica.keys(), path
        for key in numbers.split():
            assert all(bool(original[k][key]) == bool(replica[k][key]) for k in original)
            shift = [
                abs(float(original[k][key]) - float(replica[k][key]))
                for k in original
                if original[k][key]
            ]
            assert shift and all(map(isfinite, shift)), (path, key)
            record("outcomes", path, key, len(shift), shift.count(0.0), max(shift))
    diff = [r for r in results if r["entries"] != r["identical"]]
    print("Completed", len(results), "checks,", len(diff), "non-identical")
    for case in diff:
        print(case)
    if final:
        target = src / "results/replication.csv"
        with target.open("w") as f:
            output = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
            output.writeheader()
            output.writerows(results)
        print("Replayed revision", marker["commit"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path")
    p.add_argument("--final", action="store_true")
    args = p.parse_args()
    compare(args.path, args.final)
