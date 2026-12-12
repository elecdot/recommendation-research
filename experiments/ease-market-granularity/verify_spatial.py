"""Reconstruct the post hoc geographic comparisons from aggregate files only."""

import argparse
from math import isfinite

from scipy.stats import t
from verify_evidence import E, R, agree, checksum, confidence, key, load, read

POST = R / "posthoc"
NEW = E / "transfer/results"
TERMS = ("M", "S", "C", "G", "binary", "M-D", "P", "W", "W4")
COHORTS = {
    "bright": {"test": 3226},
    "fsq": {"test": 12000, "chronology": 12000},
    "transfer": {"test": 3742},
}
SERVED = ("Z", "M", "binary", "W4")


def grid(name):
    x = POST / f"{name}-additions.csv"
    log = load(x.with_suffix(".json"))
    source = NEW / "mixture-distance.json" if name == "transfer" else POST / f"{name}-spatial.json"
    assert log["grid"] == checksum(x) and log["source"] == checksum(source)
    n, m = log["screen"], log["validation"]
    assert (n, m) == ((1024, 2048) if name == "fsq" else (512, 512))
    if name != "transfer":
        spec = load(source)
        assert spec["transferred"] == load(NEW / "distance.json")["winner"]["spec"]
        assert len(spec["distance"]) == 336
        for fam, expected in (
            ("distance", spec["geodesic"]),
            ("mixture", [spec["winner"]["x"], spec["winner"]["z"]]),
        ):
            entries = [r for r in spec[fam] if r["validation"] is not None]

            def order(r, part=fam):
                cost = sum(abs(v) for v in r["key"]) if part == "mixture" else 0.0
                return (n * r["screen"] + m * r["validation"], -cost)

            win = next(r for r in entries if r["key"] == expected)
            assert order(win) == max(order(r) for r in entries)
    rows = read(x)
    assert len(rows) == len(TERMS) * 35
    ticks = {0.0} | {s * 2.0**j for j in range(-12, 5) for s in [-1, 1]}
    shared = None
    for arm in TERMS:
        scores = {float(r["tick"]): r for r in rows if r["arm"] == arm}
        assert set(scores) == ticks
        screen = sorted(scores, key=lambda j: (-float(scores[j]["screen"]), abs(j), j))
        top = {*screen[:5], 0.0, next(j for j in screen if j > 0), next(j for j in screen if j < 0)}
        assert top == {j for j, r in scores.items() if r["validation"]}
        z = (scores[0.0]["screen"], scores[0.0]["validation"])
        if shared is None:
            shared = z
        assert shared == z
        params = log["choices"][arm]
        for j, r in scores.items():
            agree(r["slope"], j * params["multiplier"])
            if j in top:
                agree(r["pooled"], (n * float(r["screen"]) + m * float(r["validation"])) / (n + m))
            else:
                assert not r["pooled"]
        ordered = sorted(top, key=lambda j: (-float(scores[j]["pooled"]), abs(j), j))
        assert [j for j, r in scores.items() if int(r["selected"])] == [ordered[0]]
        assert params["tick"] == ordered[0] and params["upper_or_lower_limit"] == (
            abs(ordered[0]) == 16
        )
        agree(params["slope"], scores[ordered[0]]["slope"])
        agree(params["pooled"], scores[ordered[0]]["pooled"])
        if arm == "M":
            assert log["choices"]["nonzero_M"]["tick"] == next(j for j in ordered if j != 0)
    print(name, "nine supplementary choices verified")
    return log


def adjusted(p, n):
    pairs = read(p)
    for r in pairs:
        diff = float(r["delta"])
        agree(float(r["left"]) - float(r["right"]), diff)
        half = t.ppf(1 - 0.025 / 36, n - 1) * float(r["se"])
        assert int(r["n"]) == n and isfinite(half)
        agree(r["lo"], diff - half)
        agree(r["hi"], diff + half)
    return pairs


def followup(name, role, n):
    if name == "transfer":
        return float(key(NEW / "deployed.csv", "arm", "k")["mix_distance", "100"]["ndcg"])
    loc = R / "assessment" / f"{name}-{role}"
    base = key(loc / "scores.csv", "model", "k")
    spatial = key(loc / "spatial-followup.csv", "model", "k")
    entries = adjusted(loc / "spatial-followup-36.csv", n)
    assert len(entries) == 12 and len(spatial) == 9
    for r in entries:
        agree(spatial[r["model"], "100"]["ndcg"], r["left"])
        agree(base[r["rival"], "100"]["ndcg"], r["right"])
    return float(spatial["distance_mixture", "100"]["ndcg"])


def joint(name, log):
    grid = POST / f"{name}-count-audit.csv"
    report = load(grid.with_suffix(".json"))
    assert checksum(grid) == report["grid"] and report["mixture"] == log["source"]
    n, m = log["screen"], log["validation"]
    raw = read(grid)
    assert len(raw) == 6 * 35 + 2 * 35**2
    picked = report["choices"]
    assert set(picked) == {"N", "M", "W4", "T", "A", "J", "NM", "NW4"}
    for arm, best in picked.items():
        data = [r for r in raw if r["arm"] == arm]
        assert len(data) == (35**2 if arm in ("NM", "NW4") else 35)
        nominated = [r for r in data if r["validation"]]
        assert sum(int(r["selected"]) for r in data) == 1
        for r in nominated:
            agree(r["pooled"], (n * float(r["screen"]) + m * float(r["validation"])) / (n + m))

        def preference(r):
            x, y = float(r["x"]), float(r["y"])
            return -float(r["pooled"]), abs(x) + abs(y), x, y

        winning = min(nominated, key=preference)
        assert int(winning["selected"]) == 1
        for keyname in ("count", "other", "x", "y", "pooled"):
            agree(winning[keyname], best[keyname])
        if arm in ("N", "M", "W4"):
            old = log["choices"]["binary" if arm == "N" else arm]
            agree(winning["other"], old["slope"])
            agree(winning["pooled"], old["pooled"])
    for k in ("M", "W4"):
        assert picked["N" + k]["pooled"] >= max(picked[k]["pooled"], picked["N"]["pooled"]) - 3e-12


def comparisons(name, role, n, log):
    z = followup(name, role, n)
    folder = NEW if name == "transfer" else R / "assessment" / f"{name}-{role}"
    estimates = key(folder / "spatial-additions.csv", "lhs", "rhs")
    assert len(estimates) == 21
    vals = {"Z": z}
    for (a, b), r in estimates.items():
        assert int(r["n"]) == n
        confidence(r, [(84, "lo_84", "hi_84")])
        for model, col in ((a, "left"), (b, "right")):
            assert isfinite(float(r[col]))
            agree(vals.setdefault(model, float(r[col])), r[col])
    assert all((a, "Z") in estimates for a in TERMS)
    assert all(("M", a) in estimates for a in TERMS if a != "M")
    for a, params in log["choices"].items():
        if params["tick"] == 0:
            agree(vals[a], z)
    if log["choices"]["M"]["tick"] != 0:
        agree(vals["nonzero_M"], vals["M"])
    vals["N"] = vals["binary"]
    controls = key(folder / "spatial-count.csv", "lhs", "rhs")
    assert len(controls) == 12
    for (a, b), r in controls.items():
        assert int(r["n"]) == n
        confidence(r, [(48, "lo_48", "hi_48")])
        for model, col in ((a, "left"), (b, "right")):
            assert isfinite(float(r[col]))
            agree(vals.setdefault(model, float(r[col])), r[col])
    served = key(folder / "spatial-serving.csv", "arm")
    cutoffs = key(folder / "spatial-depth.csv", "arm", "k")
    assert len(cutoffs) == 12
    parts = adjusted(folder / "spatial-reach-36.csv", n)
    assert len(parts) == 9
    for a in SERVED:
        row = served[a,]
        for col in ("ndcg", "recall"):
            agree(cutoffs[a, "100"][col], row[col])
            for k in ("20", "100", "500"):
                assert 0 <= float(cutoffs[a, k][col]) <= 1.0
        agree(float(row["ndcg"]) - vals[a], row["mean_change"])
        agree(float(row["ndcg"]) - z, row["vs_Z"])
        if a != "W4":
            assert int(row["different_utility"]) == 0
        if a == "Z":
            continue
        items = [r for r in parts if r["addition"] == a]
        assert {r["reach"] for r in items} == {"direct", "other_warm", "cold"}
        for col, target in (
            ("slots", 100),
            ("base_slots", 100),
            ("delta", row["vs_Z"]),
            ("right", z),
            ("left", row["ndcg"]),
        ):
            agree(sum(float(r[col]) for r in items), target)
    print(name, role, n, "profiles, paired estimates and additive components verified")


def costs(name, log):
    actual = key(POST / f"{name}-spatial-serving-cpu.csv", "arm")
    audit = key(POST / f"{name}-spatial-checks.csv", "arm")
    for k in SERVED:
        cand = actual[k,]
        assert cand["payload"] == audit[k,]["payload"]
        if k != "W4":
            assert int(audit[k,]["different_values"]) == 0
        assert int(cand["rounds"]) == 9 and int(cand["users"]) == 512
        assert 0 < float(cand["median_us"]) <= float(cand["p95_us"])
    base = int(actual["Z",]["payload"])
    if name != "transfer":
        prices = key(POST / f"{name}-spatial-cpu.csv", "label")
        assert int(prices["distance_mixture",]["payload"]) == base
    else:
        assert int(key(NEW / "cpu.csv", "model")["mix_distance",]["payload"]) == base
    nnz = log["summary"]["edges"]
    assert int(actual["M",]["payload"]) - int(actual["binary",]["payload"]) == nnz * 4
    n = 38048 if name == "transfer" else load(R / name / "split.json")["catalog_items"]
    assert int(actual["binary",]["payload"]) - base == 8 + 4 * (n + 1) + nnz * 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quality-only", action="store_true", help="Check the scores before timing."
    )
    args = parser.parse_args()
    for name, cohorts in COHORTS.items():
        info = grid(name)
        joint(name, info)
        for role, n in cohorts.items():
            comparisons(name, role, n, info)
        if not args.quality_only:
            costs(name, info)
    print(
        "36 geographic, 84 feature, 48 count and 36 contribution contrasts checked. All are post hoc."
    )
