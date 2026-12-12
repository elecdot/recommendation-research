"""Deployment specifications and the mapping from development decisions to packed arrays."""

import numpy as np
from arms import Branch
from calibration import make_branch, specs
from common import CACHE, OUT, array_hash, digest, load
from context import training_model
from pivot_controls import best, choice
from pivots import STATIC_VALUES, T_VALUES, get_operator
from ranking import Scorer
from scipy import sparse
from serving import pack_graph, pack_linear, pack_propagation, structure
from supplement import CORRECTED, G, artifact, extra_specs, make


def selected(name, feature, family="slopes"):
    record = load(OUT / name / family / artifact(feature))
    assert feature == record["spec"]
    return record["winner"]["b"]


def conditionals(name):
    rows = {"background": {"kind": "slope", "feature": "zero", "b": 0.0}}
    for spec in (*specs(name), *extra_specs(name)):
        if spec in ("market_null", "cell", "extra"):
            # The class-by-class estimators are primarily diagnostic. Keep their
            # score generation separate from the compact group-by-item layouts.
            continue
        rows[spec] = {"kind": "slope", "feature": spec, "b": selected(name, spec)}
    for label in ("free", "no_prior", "positive", "positive_density"):
        candidate = load(OUT / name / "gates" / f"{label}.json")
        rows["gate-" + label] = {
            "kind": "gate",
            "feature": candidate["spec"],
            "b": candidate["best"]["b"],
            "correction": candidate["best"]["correction"],
            "no_prior": candidate["only_positive"],
        }
    return rows


def propagation_rules(name):
    rows = {}
    for kind in ("ease", "walk"):
        for label in ("pure", "centered"):
            rows[f"{kind}_{label}_best"] = best(name, kind, "hard", T_VALUES, label)
            rows[f"{kind}_{label}_128"] = choice(name, kind, "hard", 128, label)
            rows[f"{kind}_{label}_all"] = choice(name, kind, "all", 0, label)
        rows[f"{kind}_single"] = choice(name, kind, "single", 0)
    rows["expected_128"] = choice(name, "ease", "hard", 128, "exact")
    for label in ("pure", "centered"):
        rows[f"walk_static_{label}"] = best(name, "walk", "static", STATIC_VALUES, label)
    rows["only_prior_128"] = choice(name, "ease", "hard", 128, "prior_only")
    for label in ("pure", "centered"):
        rows[f"static_{label}"] = best(name, "ease", "static", STATIC_VALUES, label)
    rows["soft_128"] = choice(name, "ease", "soft", 128)
    rows["degree_best"] = best(name, "degree", "degree", (32, 128, 0))
    for t in T_VALUES:
        rows[f"curve_{t}"] = choice(name, "ease", "hard", t)
    return rows


def nominees(name):
    rows = conditionals(name)
    for label, rule in propagation_rules(name).items():
        rows[label] = {"kind": "relay", "rule": rule}
    graph = load(OUT / name / "chosen-graphs.json")
    for key in graph:
        rows["graph_" + key] = {"kind": "graph", "family": key}
    for key, rule in load(OUT / name / "chosen-ease.json").items():
        rows["own_" + key] = {"kind": "affine", "rule": rule}
    rows["P"] = {"kind": "affine", "rule": {"ridge": 256, "a": 0.0, "b": 0.0}}
    rows["signed_256"] = {"kind": "affine", "rule": {"ridge": 256, "a": 0.0, "b": -1.0}}
    rows["absolute_256"] = {"kind": "affine", "rule": {"ridge": 256, "a": 0.0, "b": 1.0}}
    rows["popular"] = {"kind": "popularity"}
    rows["svd"] = {"kind": "svd", "rank": load(OUT / name / "user-graphs.json")["svd"]["cap"]}
    rows["positive_group"] = {"kind": "positive_group", "rule": choice(name, "group", "group", 0)}
    return rows


def grouped_positive(ctx, rule, budget):
    g = make(ctx, "alt:visits-64:positive_plain", budget).groups
    e = make(ctx, "alt:octave:positive_plain", budget).groups
    obj = pack_graph(ctx.sc.positive)
    from serving import pack_sparse

    if rule["lambda"] != 0:
        pack_sparse(obj, "proxy", g.table * np.float32(rule["lambda"]), g.codes)
    if rule["nu"] != 0:
        pack_sparse(obj, "octave", e.table * np.float32(-rule["nu"]), e.codes)
    return obj


def compile_rule(ctx, meta, allowance):
    kind = meta["kind"]
    sc = ctx.sc
    if kind == "affine":
        rule = meta["rule"]
        if rule["ridge"] != 256:
            sc = Scorer(ctx.encoder.x, training_model(ctx.name, rule["ridge"]))
        return pack_linear(
            sc, None, rule["a"], 0.0, rule["b"], Branch(explicit=sc.negative), "full"
        )
    if kind == "graph":
        path = CACHE / ctx.name / "whole" / f"{meta['family']}.npz"
        assert digest(path) == load(OUT / ctx.name / "chosen-graphs.json")[meta["family"]]["sha256"]
        return pack_graph(sparse.load_npz(path))
    if kind == "popularity":
        return structure(len(sc.freq)) | {"bias": sc.freq.astype(np.float32)}
    if kind == "svd":
        r = meta["rank"]
        with np.load(CACHE / ctx.name / "whole/svd.npz") as source:
            v = np.ascontiguousarray(source["v"][:r])
        blob = structure(len(sc.freq))
        blob["config"][2] = r
        return blob | {"u": np.ascontiguousarray(v.T), "v": v}
    if kind == "positive_group":
        return grouped_positive(ctx, meta["rule"], allowance)
    if kind == "relay":
        r = meta["rule"]
        if r["mode"] == "degree":
            from alternatives import SecondStep

            a, gamma = ctx.background
            branch = SecondStep(sc.positive, r["count"])
            return pack_linear(sc, ctx.degree, a, gamma - r["nu"], r["lambda"], branch, "degree")
        op = get_operator(ctx, r["kind"])
        return pack_propagation(op, sc.freq, r["mode"], r["count"], r["lambda"], r["nu"])
    spec, b = meta["feature"], meta["b"]
    a, gamma = ctx.background
    if kind == "gate":
        if spec == G:
            branch = make_branch(ctx, CORRECTED)
        else:
            from tables import subtract_at_support

            branch = make_branch(ctx, spec)
            branch.explicit = -subtract_at_support(branch.groups, sc.positive)
        a, c = (0.0, 0.0) if meta["no_prior"] else (a, gamma - b)
        return pack_linear(sc, ctx.degree, a, c, b, branch, spec, mask_weight=meta["correction"])
    if kind != "slope":
        raise ValueError(kind)
    if b == 0.0:
        return pack_linear(sc, ctx.degree, a, gamma, 0.0, None, "zero")
    branch = make(ctx, spec, allowance)
    return pack_linear(sc, ctx.degree, a, gamma - b, b, branch, spec)


def score_positions(ids, fold, ks):
    """Use sparse truth, with all true targets including cold ones in ideal DCG."""
    assert ids.shape == (len(fold.sample), max(ks))
    users = np.repeat(np.arange(len(ids), dtype=np.int32), ids.shape[1])
    items = ids.ravel().astype(np.int32)
    hits = np.asarray(fold.y[users, items]).reshape(ids.shape)
    assert not np.any(np.asarray(fold.h[users, items]))
    depth = np.arange(max(ks))
    discount = 1 / np.log2(depth + 2.0)
    dcg = np.cumsum(hits * discount, axis=1)
    targets = fold.y.getnnz(axis=1)
    k = np.array(ks)
    ideal = discount.cumsum()[np.minimum(k[None, :], targets[:, None]) - 1]
    return dcg[:, k - 1] / ideal, np.cumsum(hits, axis=1)[:, k - 1] / targets[:, None]


def record_id(arrays):
    return array_hash(*[arrays[key] for key in sorted(arrays)])
