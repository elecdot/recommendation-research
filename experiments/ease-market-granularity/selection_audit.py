"""Rebuild nominees and compare native validation scores to the materialized rankers."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from calibration import SLOPES, specs
from common import OUT, digest, fold_hash, load, read
from context import TASKS, development
from operating import nominees, selected
from package_models import QUANTIZED, prices
from study import write_rows
from supplement import RESTORE, artifact, extra_specs

LOGS = ("prices", "slopes", "gates", "restore", "boundary", "propagation")


def archive(name, unpack=False):
    root = OUT / name
    bundle = root / "development.jsonl.gz"
    if not unpack:
        lines = []
        for folder in LOGS:
            for path in sorted((root / folder).rglob("*.json")):
                lines.append(
                    json.dumps(
                        [str(path.relative_to(root)), digest(path), load(path)],
                        ensure_ascii=False,
                        separators=(",", ":"),
                    )
                )
        assert lines
        blob = gzip.compress(("\n".join(lines) + "\n").encode(), compresslevel=9, mtime=0)
        bundle.write_bytes(blob)
    with gzip.open(bundle, "rt") as stream:
        for line in stream:
            filename, stamp, values = json.loads(line)
            path = Path(filename)
            assert path.parts[0] in LOGS and ".." not in path.parts and path.suffix == ".json"
            dest = root / path
            if unpack and not dest.exists():
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(
                    json.dumps(values, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
                )
            assert digest(dest) == stamp and load(dest) == values


def candidate(record, n, m):
    rows = record["scores"]
    for r in rows:
        if r["validation"] is None:
            assert r["pooled"] is None
        else:
            v = (n * r["screen"] + m * r["validation"]) / (n + m)
            assert abs(v - r["pooled"]) < 1e-14
    return [r for r in rows if r["pooled"] is not None]


def verify_slopes(name, folds, n, m):
    root = OUT / name
    summary = []
    rules = list(specs(name)) + list(extra_specs(name))
    for group, options in (("slopes", rules), ("restore", RESTORE)):
        assert len(list((root / group).glob("*.json"))) == len(options)
        for feature in options:
            rec = load(root / group / artifact(feature))
            assert rec["spec"] == feature
            if "folds" in rec:
                assert rec["folds"] == folds
            additional = set()
            if group == "restore":
                additional.add(selected(name, feature))
                assert rec["anchor"] == selected(name, feature)
            assert {r["b"] for r in rec["scores"]} == set(SLOPES) | additional
            c = candidate(rec, n, m)
            order = sorted(rec["scores"], key=lambda r: (-r["screen"], abs(r["b"]), r["b"]))
            nominations = {0.0, 1.75, *additional, *(r["b"] for r in order[:3])}
            for sign in (-1, 1):
                nominations.add(next(r["b"] for r in order if r["b"] * sign > 0))
            assert {r["b"] for r in c} == nominations
            for label, sign in (("winner", 0), ("positive", 1), ("negative", -1)):
                assert rec[label] == max(
                    (r for r in c if not sign or r["b"] * sign > 0),
                    key=lambda r: (r["pooled"], -abs(r["b"]), -r["b"]),
                )
            w = rec["winner"]
            extra = {}
            if rec["boundary"]:
                b = load(root / "boundary" / group / artifact(feature))
                assert b["old"] == w
                extra = {
                    "extended_b": b["winner"]["b"],
                    "extended_pooled": b["winner"]["pooled"],
                    "extended_boundary": b["boundary"],
                }
            summary.append(
                dict(
                    family=group,
                    feature=feature,
                    anchor=rec["anchor"],
                    **w,
                    positive=rec["positive"]["b"],
                    negative=rec["negative"]["b"],
                    baseline=next(r["pooled"] for r in c if r["b"] == 0),
                    boundary=rec["boundary"],
                    extended_b=extra.get("extended_b", ""),
                    extended_pooled=extra.get("extended_pooled", ""),
                    extended_boundary=extra.get("extended_boundary", ""),
                )
            )
    write_rows(root / "selection.csv", summary)


def verify_propagation(name, folds, n, m):
    root = OUT / name
    propagation = []
    for file in sorted((root / "propagation").glob("*.json")):
        rec = load(file)
        c = candidate(rec, n, m)
        if file.stem.startswith("restore-"):
            for label, sign in (("winner", 0), ("positive", 1), ("negative", -1)):
                assert rec[label] == max(
                    (r for r in c if not sign or r["b"] * sign > 0),
                    key=lambda r: (r["pooled"], -abs(r["b"])),
                )
            base = next(r for r in c if r["b"] == 0)
            np.testing.assert_allclose(base["pooled"], rec["base"]["pooled"], atol=2e-6, rtol=0)
            continue
        assert rec["folds"] == folds
        for label, test in (
            ("centered", lambda a, b: True),
            ("pure", lambda a, b: b == 0),
            ("exact", lambda a, b: a == b),
            ("prior_only", lambda a, b: a == 0),
        ):
            best = max(
                (r for r in c if test(r["lambda"], r["nu"])),
                key=lambda r: (r["pooled"], -abs(r["lambda"]), -abs(r["nu"])),
            )
            assert best == rec["winners"][label]
            propagation.append(
                dict(
                    operator=rec["operator"],
                    mode=rec["mode"],
                    count=rec["cap"],
                    choice=label,
                    **best,
                )
            )
    write_rows(root / "propagation.csv", propagation)


def validation_target(name, label, rule):
    path = OUT / name
    kind = rule["kind"]
    if label == "background":
        return next(r for r in load(path / "slopes/full.json")["scores"] if r["b"] == 0)[
            "validation"
        ]
    if kind == "slope":
        return load(path / "slopes" / artifact(label))["winner"]["validation"]
    if kind == "gate":
        return load(path / "gates" / (label[5:] + ".json"))["best"]["validation"]
    if kind == "graph":
        return load(path / "chosen-graphs.json")[rule["family"]]["validation"]
    if kind == "svd":
        return load(path / "user-graphs.json")["svd"]["validation"]
    if kind == "popularity":
        return None
    r = rule["rule"]
    if "validation" in r:
        return r["validation"]
    return float(
        next(
            k
            for k in read(path / "ease/ridge-256.csv")
            if float(k["a"]) == r["a"] and float(k["b"]) == r["b"]
        )["validation"]
    )


def audit(name):
    screen, valid = development(name, "screen"), development(name, "validation")
    folds = [fold_hash(screen), fold_hash(valid)]
    n, m = len(screen.sample), len(valid.sample)
    verify_slopes(name, folds, n, m)
    verify_propagation(name, folds, n, m)
    root = OUT / name
    for path in (root / "gates").glob("*.json"):
        rec = load(path)
        assert rec["best"] == max(
            candidate(rec, n, m), key=lambda r: (r["pooled"], -abs(r["correction"]), -abs(r["b"]))
        )
    rules = nominees(name)
    scoring = read(root / "models.csv")
    assert (
        len(scoring) == len(rules) + len(QUANTIZED) == len(list((root / "prices").glob("*.json")))
    )
    differences = []
    for row in scoring:
        item = row["label"]
        label = item.removesuffix("-int8")
        q = item != label
        info = load(prices(name, item))
        rule = rules[label]
        assert info["specification"] == (rule | ({"int8": True} if q else {}))
        assert info["file_sha256"] == row["file_sha256"]
        target = validation_target(name, label, rule)
        actual = float(row["valid_ndcg100"])
        delta = actual - target if target is not None else ""
        differences.append(
            {"label": item, "quantized": q, "native": target, "packed": actual, "difference": delta}
        )
    write_rows(root / "score-audit.csv", differences)
    native = [r for r in differences if r["native"] is not None and not r["quantized"]]
    largest = sorted(native, key=lambda r: -abs(r["difference"]))
    print(name, len(native), [(r["label"], r["difference"]) for r in largest[:6]], flush=True)
    archive(name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--unpack", action="store_true")
    parser.add_argument("--platform", nargs="+", choices=TASKS, default=TASKS)
    args = parser.parse_args()
    for n in args.platform:
        if args.unpack:
            archive(n, True)
        else:
            audit(n)
