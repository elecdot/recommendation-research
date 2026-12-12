"""Freeze the complete pre-assessment inputs. Generate a reserved cohort only after verification."""

import argparse
import hashlib
import json
import subprocess

import numpy as np
from common import (
    CACHE,
    HERE,
    OUT,
    ROOT,
    array_hash,
    digest,
    fold_hash,
    load,
    new_fold,
    read,
    save_json,
    yelp_cohorts,
)
from context import TASKS, context, development
from contrasts import JOINT, MAIN, TRANSFER
from external_fit import reference_table
from geo_cohorts import load_cohort, open_final, partition, training
from incidence import MATCH
from incidence import path as incidence_path
from margins import split_profiles
from native_scores import evaluation_rules, relay_specs, restores
from operating import nominees
from package_models import QUANTIZED, prices
from scipy import sparse
from selection_audit import LOGS

ROLES = {"yelp": ("development",), "fsq": ("test", "chronology", "suffix"), "bright": ("test",)}
EXTRA = ("benchmark.py", "dry_run.py", "certificate.py", "counterexamples.py", "thread_audit.py")


def seal_path(name):
    return OUT / name / "pre-assessment.json"


def bundle(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()


def code_paths():
    shared = (
        HERE.parent / "ease-activity-null",
        HERE.parent / "ease-background-range",
        ROOT / "agents/ease-negative-weight-ranking",
    )
    paths = [
        k
        for folder in (HERE, *shared)
        for pattern in ("*.cpp", "*.py")
        for k in folder.glob(pattern)
        if k.name not in EXTRA
    ]
    paths.extend(
        HERE / k
        for k in (
            "confirmation.md",
            "diagnostic-design.md",
            "propagation-design.md",
            "model-plan.md",
            "additional-selection.md",
            "operating-assessment.md",
            "external-design.md",
            "resolution-design.md",
        )
    )
    paths.extend(ROOT / k for k in ("pyproject.toml", "uv.lock"))
    return sorted(set(paths))


def hashes(paths):
    return {str(path.relative_to(ROOT)): digest(path) for path in sorted(paths)}


def records(name):
    root = OUT / name
    files = [
        "chosen-ease.json",
        "chosen-graphs.json",
        "user-graphs.json",
        "models.csv",
        "score-audit.csv",
        "development.jsonl.gz",
        "selection.csv",
        "incidence.json",
        "incidence.csv",
        "two-sides.csv",
        "conditioned.json",
        "recovery.json",
        "stress.csv",
        "propagation.csv",
        "matched-pivots.csv",
    ]
    if name != "yelp":
        files.extend(
            [
                "archive.json",
                "split.json",
                "background.json",
                "degree.json",
                "market.json",
                "extra.json",
                "conditioned-fits.csv",
                *[f"fit-{r}.json" for r in (64, 128, 256, 512, 1024, 2048)],
            ]
        )
    others = [
        p
        for group in ("blocks", "dense", "matched-pivots", "stress", "ease")
        for p in (root / group).glob("*")
        if p.suffix in (".json", ".csv")
    ]
    others.extend(
        [
            OUT / "worlds/screen/00-pilot.json",
            OUT / "stability/training.json",
            OUT / "resolution/support.csv",
        ]
    )
    return hashes([root / f for f in files] + others)


def detailed_hash(name):
    all_logs = [f for task in LOGS for f in (OUT / name / task).rglob("*.json")]
    return bundle(hashes(all_logs))


def binary_fingerprint(x):
    assert x.has_canonical_format and np.all(x.data == 1)
    return array_hash(np.array(x.shape, dtype=np.int64), x.indptr, x.indices, x.data)


def verify_fold(fold):
    assert not fold.h.multiply(fold.y).nnz and np.all(fold.y.getnnz(axis=1) > 0)
    assert not fold.known_dislikes.nnz and not fold.dislikes.nnz
    return [binary_fingerprint(x) for x in (fold.h, fold.y)]


def training_identity(name):
    ctx = context(name)
    x = ctx.encoder.x
    sc = ctx.sc
    r = {
        "x": binary_fingerprint(x),
        "catalog": array_hash(ctx.market),
        "positive": array_hash(sc.positive.indptr, sc.positive.indices, sc.positive.data),
        "negative": array_hash(sc.negative.indptr, sc.negative.indices, sc.negative.data),
        "degree": array_hash(ctx.degree),
        "market": array_hash(ctx.null().table),
        "background": ctx.background,
        "scale": float(ctx.scale),
    }
    if name != "yelp":
        r["extra"] = array_hash(reference_table(name, "extra"))
    r["classes"] = {
        k: array_hash(ctx.encoder.codes(k))
        for k in ("backoff", "visits-64", "exact", "octave", "both")
    }
    r["development"] = [verify_fold(development(name, k)) for k in ("screen", "validation")]
    return r


def build(name):
    root = OUT / name
    fleet = nominees(name)
    prices_list = read(root / "models.csv")
    labels = [*fleet, *(k + "-int8" for k in QUANTIZED)]
    assert labels == [r["label"] for r in prices_list]
    assert len(set(labels)) == len(labels)
    for label, r in zip(labels, prices_list):
        file = CACHE / name / "packed" / (label.replace(":", "-") + ".npz")
        rec = load(prices(name, label))
        assert rec["file_sha256"] == r["file_sha256"] == digest(file)
        base = label.removesuffix("-int8")
        assert rec["specification"] == fleet[base] | ({"int8": True} if base != label else {})
    for label in MATCH:
        assert load(root / "incidence.json")[label]["sha256"] == digest(incidence_path(name, label))
    audit = [
        r for r in read(root / "score-audit.csv") if r["quantized"] == "False" and r["difference"]
    ]
    error = max(abs(float(r["difference"])) for r in audit)
    assert error < 1e-5 and len(audit) == len(fleet) - 1
    data = training_identity(name)
    arms = {
        "conditional": evaluation_rules(name),
        "restoration": restores(name),
        "pivot": relay_specs(name),
        "algorithm": {k: v for k, v in fleet.items() if v["kind"] != "slope"},
    }
    if name in ("fsq", "bright"):
        assert all(not (root / f"{role}-cohort.json").exists() for role in ROLES[name])
        assert all(not (CACHE / name / role / "target.npz").exists() for role in ROLES[name])
    protocols = (*MAIN, *TRANSFER, *JOINT)
    return {
        "study": "ease-market-granularity",
        "platform": name,
        "split_sha256": digest(root / "split.json") if name != "yelp" else None,
        "training": data,
        "source": hashes(code_paths()),
        "records": records(name),
        "grid_logs": detailed_hash(name),
        "labels": labels,
        "nominees": bundle(fleet),
        "arms": arms,
        "validation_error": error,
        "contrasts": protocols,
        "roles": ROLES[name],
        "suffix_seed": 874514 if name == "fsq" else None,
        "ks": [20, 100, 500],
    }


def verify(name, tracked=True):
    path = seal_path(name)
    r = load(path)
    assert r["platform"] == name
    if tracked:
        text = subprocess.check_output(
            ["git", "show", "HEAD:" + str(path.relative_to(ROOT))], cwd=ROOT
        )
        assert text == path.read_bytes(), "The pre-assessment file must be committed before use."
    failures = [k for k, v in r["source"].items() if digest(ROOT / k) != v]
    if failures:
        raise RuntimeError("Different scoring sources " + str(failures))
    for k, v in r["records"].items():
        assert digest(ROOT / k) == v, k
    assert detailed_hash(name) == r["grid_logs"] and bundle(nominees(name)) == r["nominees"]
    assert bundle(training_identity(name)) == bundle(r["training"])
    return r


def suffix(path):
    name = "fsq"
    rec = load(path)
    info = load(OUT / name / "split.json")
    assert rec["split_sha256"] == digest(OUT / name / "split.json")
    assert info["preparation_sha256"] == digest(HERE / "geo_cohorts.py")
    events, items, dictionary, rest, groups = partition(name)
    assert (
        array_hash(items) == info["catalog_sha256"]
        and array_hash(dictionary) == info["dictionary_sha256"]
    )
    for label, positions in groups.items():
        assert (
            array_hash(rest[positions].astype("<i8")) == info["groups"][label]["positions_sha256"]
        )
    ids = groups["unused"]
    assert len(ids) == 16789 and rec["suffix_seed"] == 874514
    union = events[ids].astype(np.float32)
    union.data.fill(1)
    size = union.getnnz(axis=1)
    keep = size - np.rint(0.8 * size).astype(int)
    h, y = split_profiles(union, keep, rec["suffix_seed"])
    fold = new_fold(h, y)
    np.testing.assert_array_equal(y.getnnz(axis=1), size - keep)
    assert (h + y != union).nnz == 0
    folder = CACHE / name / "suffix"
    folder.mkdir(parents=True, exist_ok=True)
    sparse.save_npz(folder / "history.npz", h)
    sparse.save_npz(folder / "target.npz", y)
    cold = training(name)[0].getnnz(axis=0) == 0
    save_json(
        OUT / name / "suffix-cohort.json",
        {
            "screen_lock": digest(path),
            "seed": rec["suffix_seed"],
            "matrices": fold_hash(fold),
            "history": h.nnz,
            "targets": y.nnz,
            "cold_history": h[:, cold].nnz,
            "cold_targets": y[:, cold].nnz,
        },
    )
    return fold


def open_role(name, role, already=False):
    assert role in ROLES[name]
    if name == "yelp":
        return yelp_cohorts()[1]
    path = seal_path(name)
    log = OUT / name / f"{role}-cohort.json"
    if log.exists():
        r = load(log)
        assert r["screen_lock"] == digest(path)
        fold = load_cohort(name, role)
    else:
        if already:
            raise ValueError("Use the prepare step with the selection record first")
        fold = suffix(path) if role == "suffix" else open_final(name, role, path)
    split = load(OUT / name / "split.json")
    label = "unused" if role == "suffix" else role
    assert len(fold.sample) == split["groups"][label]["n"]
    lengths = (fold.h + fold.y).getnnz(axis=1)
    np.testing.assert_array_equal(
        fold.h.getnnz(axis=1), lengths - np.rint(0.8 * lengths).astype(int)
    )
    signatures = verify_fold(fold)
    if already:
        assert load(log)["binary"] == signatures
    else:
        meta = load(log)
        if "binary" in meta:
            assert meta["binary"] == signatures
        save_json(
            log,
            {
                **meta,
                "binary": signatures,
                "user_order": split["groups"][label]["positions_sha256"],
                "rows": len(fold.sample),
            },
        )
    return fold


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("seal", "verify", "prepare"))
    parser.add_argument("platform", nargs="+", choices=TASKS)
    args = parser.parse_args()
    for platform in args.platform:
        if args.action == "seal":
            save_json(seal_path(platform), build(platform))
            verify(platform, False)
        else:
            verify(platform)
        if args.action == "prepare":
            for role in ROLES[platform]:
                v = open_role(platform, role)
                print(platform, role, len(v.sample), fold_hash(v), flush=True)
        print(platform, args.action, digest(seal_path(platform)), flush=True)
