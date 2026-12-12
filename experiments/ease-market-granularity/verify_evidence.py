"""Recompute the published claims from public aggregate CSV files, with no local profiles required."""

import csv
import gzip
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.stats import beta, t

E = Path(__file__).resolve().parent
R = E / "results"
ROOT = E.parents[1]


def load(p):
    return json.loads(p.read_text())


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def key(p, *keys):
    rows = read(p)
    data = {tuple(r[s] for s in keys): r for r in rows}
    assert len(data) == len(rows)
    return data


def agree(a, b, tolerance=3e-12):
    if abs(float(a) - float(b)) > tolerance:
        raise ValueError((a, b, tolerance))


def checksum(p):
    return sha256(p.read_bytes()).hexdigest()


def confidence(row, families=()):
    est, se, n = float(row["delta"]), float(row["se"]), int(row["n"])
    agree(est, float(row["left"]) - float(row["right"]))
    for num, lo, hi in [(1, "lo", "hi"), *families]:
        if row.get(lo, "") == "":
            continue
        half = t.ppf(1 - 0.025 / num, n - 1) * se
        agree(row[lo], est - half)
        agree(row[hi], est + half)


def coefficients():
    for platform in ("bright", "yelp", "fsq"):
        p = R / platform
        evidence = load(p / "pre-assessment.json")
        for label in ("records", "source"):
            for path, h in evidence[label].items():
                if checksum(ROOT / path) != h:
                    raise ValueError(path)
        logs = {}
        with gzip.open(p / "development.jsonl.gz", "rt") as f:
            for line in f:
                name, h, record = json.loads(line)
                binary = (
                    json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
                ).encode()
                assert sha256(binary).hexdigest() == h
                logs[str((p / name).relative_to(ROOT))] = h
        assert (
            sha256(json.dumps(logs, sort_keys=True, ensure_ascii=False).encode()).hexdigest()
            == evidence["grid_logs"]
        )
        e = read(p / "coefficient-error.csv")[0]
        for comparator in ("ordinary", "corrected"):
            agree(
                float(e["broadcast_sse"]) - float(e[comparator + "_sse"]),
                e["broadcast_minus_" + comparator + "_prediction"],
                0.00002,
            )
        cert = read(p / "exclusion.csv")[0]
        assert int(cert["unknown_warm_offdiag"]) - int(cert["excluded_both_tight"]) >= int(
            cert["negative"]
        )
        recover = load(p / "recovery.json")
        for item in ("first", "fit"):
            rec = recover[item]
            agree(rec["recall"], rec["common"] / int(cert["negative"]))
            agree(rec["precision"], rec["common"] / rec["nnz"])
        print(platform, len(logs), "selection logs verified, support and recovery checks passed.")


def worlds():
    path = R / "worlds"
    grid = load(path / "screen-lock.json")
    for f, v in grid["screens"].items():
        assert checksum(path / "screen" / f) == v
    assert len(grid["screens"]) == 50
    assert checksum(path / "screen-lock.json") == load(path / "local-lock.json")["screen_lock"]
    raw = key(path / "outcomes.csv", "world", "pool", "contrast", "k")
    for row in read(path / "recurrence.csv"):
        vals = np.array(
            [
                float(raw[(str(w), row["pool"], row["contrast"], row["k"])]["delta"])
                for w in range(25)
            ]
        )
        v = vals[1:]
        agree(row["observed"], vals[0])
        agree(row["world_mean"], v.mean())
        assert int(row["hits"]) == (v >= vals[0]).sum()
        assert int(row["above_prior"]) == (v >= 0.003827133330914594).sum()
        assert int(row["above_002"]) == (v >= 0.002).sum()
    calc = key(R / "resolution/draws.csv", "world", "contrast", "component")
    for row in read(R / "resolution/frequencies.csv"):
        contrast = row["contrast"]
        bank = range(1, 25) if row["bank"] == "initial" else range(25, 73)
        observed = float(calc[("0", contrast, "total")]["delta"])
        agree(row["real"], observed)
        sim = np.array([float(calc[(str(i), contrast, "total")]["delta"]) for i in bank])
        k, n = int((sim >= observed).sum()), len(sim)
        agree(row["mean"], sim.mean())
        assert k == int(row["hits"])
        agree(row["simultaneous_upper_one"], beta.ppf(1 - 0.05 / 3, k + 1, n - k) if k < n else 1.0)
    print("All 24 original and 48 fresh conditional checks agree.")


def locations():
    total = 0
    labels = ("fsq-test", "fsq-chronology", "fsq-suffix", "bright-test", "yelp-development")
    for label in labels:
        p = R / "assessment" / label
        name, role = label.split("-")
        scores = key(p / "scores.csv", "model", "k")
        n = int(scores["full", "100"]["users"])
        if name != "yelp":
            total += n
        manifest = load(p / "manifest.json")
        assert manifest["seal"] == checksum(R / name / "pre-assessment.json")
        assert len(scores) == 3 * sum(rec["recorded"] for rec in manifest["records"])
        if name != "yelp":
            f = load(R / name / f"{role}-cohort.json")
            assert f["screen_lock"] == manifest["seal"] and f["rows"] == n
        for title, families in (("conditional", (8, 12)), ("propagation", (8, 18, 25, 37))):
            file = p / f"{title}.csv"
            if not file.exists():
                continue
            for row in read(file):
                a, b = row["lhs"], row["rhs"]
                if a == "broadcast_gain":
                    base = float(scores["ref_background", "100"]["ndcg"])
                    left = float(scores["ref_alt:visits-64:nonzero_mean", "100"]["ndcg"]) - base
                    right = 0.75 * (float(scores["ref_full", "100"]["ndcg"]) - base)
                else:
                    left = float(scores[a, "100"]["ndcg"])
                    right = float(scores[b, "100"]["ndcg"])
                agree(left - right, row["delta"])
                confidence(row, [(num, f"lo_{num}", f"hi_{num}") for num in families])
        if role != "suffix":
            path = key(p / "support.csv", "lhs", "rhs")

            def gap(x, y, items=path):
                return float(items[x, y]["delta"])

            agree(gap("G", "M"), gap("G", "C") + gap("C", "S") + gap("S", "M"))
            agree(gap("G", "M"), gap("M_plus", "M") - gap("M_plus", "G"))
            game = key(p / "crossed-order.csv", "group", "lhs", "rhs", "term")
            for (scheme, lhs, rhs, part), r in game.items():
                if part != "total":
                    continue
                cols = [
                    float(game[scheme, lhs, rhs, k]["delta"])
                    for k in ("members", "group_positions")
                ]
                agree(r["delta"], sum(cols))
        print(label, n, "profiles,", len(scores) // 3, "scored variants")
    return total


def contexts():
    dest = E / "fragment/results"
    meta = load(dest / "lock.json")
    assert checksum(dest / "lock.json") == load(dest / "test.json")["lock"]
    for path, h in meta["sources"].items():
        assert checksum(ROOT / path) == h
    for section in ("choices", "models"):
        for path, h in meta[section].items():
            assert checksum(dest / ("choices" if section == "choices" else "fits") / path) == h
    weights = np.arange(18, 30)
    sizes = np.asarray(load(dest / "split.json")["counts"])
    np.testing.assert_array_equal(
        [sizes.sum(), sizes @ weights, sizes @ (weights * (weights - 1))], [13710, 325096, 7493226]
    )
    data = key(dest / "test-scores.csv", "block", "arm", "score")

    def value(label, code, depth, blocks=range(1, 7)):
        return np.mean([float(data[str(i), label, code + str(depth)]["mean"]) for i in blocks])

    def delta(label, d):
        return value(label, "G", d) - value(label, "M", d)

    u, v, p, q, s, z = [delta(a, d) for a in ("intact", "fragmented", "expected") for d in (6, 2)]
    diffs = [u, v, p, q, v - u, p - u, q - v - p + u, q - u, s - u, p - s, z - v, q - z]
    for b in (-1, 0):
        for d in (6, 2):
            diffs.append(value("intact", "BG", d, [b]) - value("intact", "BM", d, [b]))
    for row, result in zip(read(dest / "test-primary.csv"), diffs, strict=True):
        agree(row["delta"], result)
        confidence(row, [(16, "lo16", "hi16")])
    print("All 16 paired context contrasts agree with per-block values.")
    return meta["n"]


def transfer():
    dest = E / "transfer/results"
    lock = load(dest / "lock.json")
    for path, v in lock["sources"].items():
        assert checksum(ROOT / path) == v, path
    assert checksum(dest / "lock.json") == load(dest / "assessed.json")["lock"]
    assert load(dest / "origin.json")["missing_pairs"] == 0
    scores = key(dest / "scores.csv", "model", "k")
    for name, n in (("results", 16), ("pruning", 6)):
        rows = read(dest / f"{name}.csv")
        assert len(rows) == n
        for row in rows:
            agree(
                row["delta"],
                float(scores[row["lhs"], "100"]["ndcg"]) - float(scores[row["rhs"], "100"]["ndcg"]),
            )
            confidence(row, [(n, f"lo_{n}", f"hi_{n}"), (22, "lo_22", "hi_22")])
    print("Gowalla audit and two comparison families agree.")
    return load(dest / "test-cohort.json")["rows"]


if __name__ == "__main__":
    coefficients()
    worlds()
    people = locations() + contexts() + transfer()
    assert people == 59757
    print(people, "new evaluation profiles across separate cohorts. No pooling of tests.")
