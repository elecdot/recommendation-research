"""Original score algebra for the controlled interventions. No parameter is estimated here."""

from collections import defaultdict

import numpy as np
from calibration import make_branch
from common import KS, OUT, load
from context import features
from exposure import Projector
from metrics import rank
from operating import selected
from pivot_controls import mechanisms
from pivots import Propagation
from supplement import CITY, CORRECTED, PLAIN, RESTORE, G, artifact, make
from worlds import RESULT


def evaluation_rules(name):
    branches = tuple(
        dict.fromkeys(
            [
                "full",
                *RESTORE,
                "cell",
                "group:exact:reuse",
                "alt:visits-64:strict_broadcast",
                "zero",
            ]
            + (["extra"] if name != "yelp" else [])
        )
    )
    return {k: selected(name, k) for k in branches}


def restores(name):
    result = {}
    for key in RESTORE:
        r = load(OUT / name / "restore" / artifact(key))
        b = selected(name, key)
        assert r["anchor"] == b
        assert {0, b} <= {w["b"] for w in r["scores"] if w["pooled"] is not None}
        result[key] = {k: r[k]["b"] for k in ("winner", "positive", "negative")} | {
            "zero": 0.0,
            "b": b,
        }
    return result


def background(name):
    if name == "yelp":
        return load(RESULT / "screen/00-pilot.json")
    return load(OUT / name / "background.json")


def structural(ctx, fold):
    name = ctx.name
    slopes = evaluation_rules(name)
    restore = restores(name)
    branches = {key: make(ctx, key, None) for key in slopes if key != "full"}
    selector = background(name)
    old = selector["selection"]["primary"]
    monitor = Projector(ctx.market, ctx.sc.freq)
    scores = defaultdict(list)
    projections = defaultdict(list)
    positions = (
        "background",
        "full",
        G,
        PLAIN,
        CORRECTED,
        CITY,
        "group:exact",
        "group:exact:reuse",
        "market_null",
        "cell",
    )
    z = slopes["full"]
    g = slopes[G]
    for h, y, p, e, d, m, base in features(ctx, fold):
        x = {"full": m}
        for key, op in branches.items():
            x[key] = op.score(h)
        b0 = rank(base, y)
        scores["ref_background"].append(b0)
        projections["ref_background"].append(monitor.score(base, y))
        for key, b in slopes.items():
            value = base + np.float32(b) * (x[key] - d)
            ndcg = rank(value, y) if b else b0
            scores["ref_" + key].append(ndcg)
            if key in positions:
                projections["ref_" + key].append(monitor.score(value, y))
            if key != "full":
                scores["common_" + key].append(
                    rank(base + np.float32(z) * (x[key] - d), y) if z != b else ndcg
                )
            if key not in restore:
                continue
            cache = {0.0: ndcg}
            for role, delta in restore[key].items():
                if delta not in cache:
                    cache[delta] = rank(value + np.float32(delta) * (m - x[key]), y)
                scores["restore_" + key + "_" + role].append(cache[delta])
        # Separate mean changes from the positive-support correction.
        q, mu, replaced = x[PLAIN], x[G], x[CORRECTED]
        mass = mu - replaced
        assert mass.min() >= -1.0e-6
        np.testing.assert_allclose(mu, branches[CORRECTED].groups.score(h), rtol=1e-6, atol=2e-7)
        np.testing.assert_allclose(
            mass, -(h @ branches[CORRECTED].explicit).toarray(), rtol=2e-6, atol=3e-7
        )
        for key, delta in {
            "locked_plain": q - d,
            "locked_correction": replaced - d,
            "locked_plain_minus_mask": q - d - mass,
            "locked_mask_only": mass,
            "locked_minus_mask": -mass,
            "locked_boost_only": mu - q,
            "locked_minus_D": -d,
        }.items():
            scores[key].append(rank(base + np.float32(g) * delta, y))
        for key, t in (
            ("historic_b", 1.75),
            ("direct_b", old["direct"]),
            ("transfer_b", old["full"][2]),
        ):
            scores[key].append(rank(base + np.float32(t) * (m - d), y))
        a, c, b = old["full"]
        scores["full_grid_rebased"].append(
            rank(p + np.float32(a) * e + np.float32(c * ctx.scale) * d + np.float32(b) * (m - e), y)
        )
        if name != "yelp":
            scores["extra_at_main"].append(
                rank(base + np.float32(slopes["market_null"]) * (x["extra"] - d), y)
            )
        for tag, k in (("Q", "group:exact"), ("Qplus", "group:exact:reuse"), ("N", "market_null")):
            scores["historic_" + tag].append(rank(base + 1.75 * (x[k] - d), y))
    scores = {k: np.concatenate(v) for k, v in scores.items()}
    projections = {k: np.concatenate(v) for k, v in projections.items()}
    for key, v in projections.items():
        np.testing.assert_allclose(v[:, 0, 0], scores[key][:, 1], atol=2.0e-13, rtol=0)
    for key in RESTORE:
        np.testing.assert_array_equal(scores["restore_" + key + "_zero"], scores["ref_" + key])
    return scores, projections


def expanded(ctx, fold):
    from supplement import cost_proxy

    root = OUT / ctx.name / "boundary"
    out = {}
    for f in sorted(root.glob("*/*.json")):
        r = load(f)
        spec = r["spec"]
        choice = r["winner"]["b"]
        if choice == r["old"]["b"]:
            continue
        proxy = make(ctx, spec, cost_proxy(make_branch(ctx, G)))
        results = []
        for h, y, _, _, d, m, base in features(ctx, fold):
            value = proxy.score(h)
            if f.parent.name == "restore":
                base = base + np.float32(selected(ctx.name, spec)) * (value - d)
                axis = m - value
            else:
                axis = value - d
            results.append(rank(base + np.float32(choice) * axis, y))
        out["wide_" + f.parent.name + "_" + spec] = np.concatenate(results)
    return out


def relay_specs(name):
    results = {}
    for label, params in mechanisms(name).items():
        r = load(OUT / name / "propagation" / f"restore-{label}.json")
        assert r["base"] == params
        choices = {key: r[key]["b"] for key in ("winner", "positive", "negative")} | {
            "base": 0.0,
            "standard": 1.75,
        }
        assert choices["negative"] < 0 < choices["positive"]
        results[label] = (params, choices)
    return results


def relay(ctx, fold):
    out = defaultdict(list)
    for label, (winner, choices) in relay_specs(ctx.name).items():
        t = winner["count"]
        op = Propagation(ctx.sc.positive, ctx.sc.freq, "hard" if t else "all", t)
        for h, y, p, _, d, m, background in features(ctx, fold):
            first = op.run(h)
            base = background if label == "degree" else p
            prior = d if label == "degree" else first.prior
            actual = (
                base
                + np.float32(winner["lambda"]) * first.second
                - np.float32(winner["nu"]) * prior
            )
            cache = {}
            for key, b in choices.items():
                if b not in cache:
                    cache[b] = rank(actual + np.float32(b) * (m - d), y, KS)
                out["relay_" + label + "_" + key].append(cache[b])
    return {k: np.concatenate(v) for k, v in out.items()}
