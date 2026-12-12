"""Run frozen full-catalog comparisons, keeping user-level evidence in the local artifact tree."""

import argparse
import gc
from collections import defaultdict

import dense
import external_masks
import matching
import numpy as np
import response_checks
import stress
from common import (
    CACHE,
    KS,
    OUT,
    array_hash,
    digest,
    fold_hash,
    load,
    save_arrays,
    save_json,
)
from context import TASKS, context
from incidence import MATCH, Factorized
from incidence import path as incidence_path
from mechanism_paths import finite, resolution
from native_scores import expanded, relay, structural
from operating import nominees, score_positions, selected
from package_models import QUANTIZED, prices
from sealed import ROLES, open_role, seal_path, verify
from serving import Runtime
from supplement import CITY, CORRECTED, G

PARTS = (
    "packed",
    "native",
    "relay",
    "expansion",
    "users",
    "competition",
    "sensitivity",
    "blocks",
    "paths",
    "dense",
)
REACH = {
    "background",
    "full",
    "P",
    "own_tuned",
    "own_signed",
    "own_absolute",
    "ease_centered_128",
    "ease_pure_best",
    "ease_centered_best",
    "degree_best",
    "walk_centered_best",
    "walk_static_centered",
    "graph_walk",
    "walk_centered_all",
    "positive_group",
    G,
    CITY,
    CORRECTED,
    "group:exact",
    "group:exact:reuse",
}
AUDIT = (
    "background",
    "full",
    G,
    CORRECTED,
    CITY,
    "degree_best",
    "ease_centered_128",
    "walk_centered_best",
    "P",
    "own_tuned",
    "graph_walk",
)


def available(name, role):
    return tuple(
        k
        for k in PARTS
        if not (
            (role == "suffix" and k in ("native", "blocks", "paths"))
            or (role in ("chronology", "development") and k == "paths")
        )
    )


def folder(name, role):
    return CACHE / name / "events" / role


def fleet(name, role):
    controls = nominees(name)
    all_names = [*controls, *(k + "-int8" for k in QUANTIZED)]
    if role == "suffix":
        all_names = [
            k
            for k in all_names
            if k in REACH
            or k in ("svd", "signed_256", "absolute_256", "popular")
            or k.startswith(
                (
                    "ease_",
                    "walk_",
                    "static_",
                    "only_prior",
                    "curve_",
                    "graph_",
                    "own_",
                    "expected_",
                    "soft_",
                )
            )
            or k.endswith("-int8")
        ]
    return [*all_names, *("incidence_" + k for k in MATCH)]


def deployed(name, key):
    if key.startswith("incidence_"):
        label = key[len("incidence_") :]
        src = incidence_path(name, label)
        assert digest(src) == load(OUT / name / "incidence.json")[label]["sha256"]
        return Factorized.read(src)
    src = CACHE / name / "packed" / (key.replace(":", "-") + ".npz")
    assert digest(src) == load(prices(name, key))["file_sha256"]
    return Runtime.read(src)


def pack_scores(ctx, role, fold):
    keys = fleet(ctx.name, role)
    graphs = ctx.encoder.x
    product = (graphs.T @ graphs).tocsr()
    product.setdiag(0.0)
    product.eliminate_zeros()
    direct = (fold.h @ product).tocsr()
    del product
    events, recalls, reach, tables, comparisons = {}, {}, {}, {}, {}
    indices = {}
    audit = folder(ctx.name, role) / "sample-rankings"
    for i, key in enumerate(keys):
        model = deployed(ctx.name, key)
        ids = model.predict(fold.h, max(KS))[0]
        n, r = score_positions(ids, fold, KS)
        events[key] = n
        recalls[key] = r
        indices[key] = array_hash(ids)
        if key in REACH:
            u = response_checks.contribution(fold, ids, direct)
            np.testing.assert_allclose(u[:, 0] + u[:, 1], n[:, 1], atol=2e-13, rtol=0)
            reach[key] = u
        if key in MATCH or key in QUANTIZED:
            tables[key] = ids[:, :100].copy()
        if key.startswith("incidence_"):
            mirrored = key[len("incidence_") :]
            comparisons[key] = response_checks.compare_lists(ids[:, :100], tables[mirrored])
        if key.endswith("-int8"):
            comparisons[key] = response_checks.compare_lists(ids[:, :100], tables[key[:-5]])
        if key in AUDIT or key.startswith("incidence_"):
            save_arrays(audit / (key.replace(":", "-") + ".npz"), ids=ids[:128])
        if i % 20 == 0:
            print(ctx.name, role, "packed", i + 1, len(keys), flush=True)
        del model, ids
    return events, {"recall": recalls, "reach": reach, "membership": comparisons}, indices


def perform(name, role, part, fold):
    if part == "dense":
        return dense.evaluate(name, fold), {}, {}
    ctx = context(name)
    if part == "packed":
        return pack_scores(ctx, role, fold)
    if part == "native":
        scores, projections = structural(ctx, fold)
        scores.update(expanded(ctx, fold))
        scores.update(external_masks.evaluate(ctx, fold))
        return scores, {"projection": projections}, {}
    if part == "relay":
        return relay(ctx, fold), {}, {}
    if part == "expansion":
        scores, proj, diag = response_checks.additions(ctx, fold)
        return scores, {"projection": proj, "diagnostics": diag}, {}
    if part == "users":
        return response_checks.users(ctx, fold), {}, {}
    if part == "competition":
        return matching.evaluate(ctx, fold), {}, {}
    if part == "sensitivity":
        return stress.assessment(ctx, fold), {}, {}
    if part == "blocks":
        return response_checks.paired_blocks(ctx, fold), {}, {}
    if part == "paths":
        b = selected(name, "full")
        return (
            {},
            {"attribution": {"factors": resolution(ctx, fold, b), "penalty": finite(ctx, fold, b)}},
            {},
        )
    raise ValueError(part)


def validate(name, role, part, seal):
    root = folder(name, role)
    info = load(root / (part + ".json"))
    assert info["seal"] == seal and info["cohort"] == fold_hash(open_role(name, role, True))
    for file, stamp in info["files"].items():
        assert digest(root / file) == stamp
    return info


def run(name, role, parts, trial=False):
    if trial:
        assert name == "yelp" and role == "development"
        seal = "trial"
    else:
        verify(name)
        seal = digest(seal_path(name))
    fold = open_role(name, role, True)
    dest = folder(name, role)
    for part in parts:
        if part not in available(name, role):
            continue
        info = dest / (part + ".json")
        if info.exists() and load(info)["seal"] == seal:
            validate(name, role, part, seal)
            print(name, role, part, "verified", flush=True)
            continue
        scores, data, indices = perform(name, role, part, fold)
        for label, v in scores.items():
            assert (
                v.shape == (len(fold.sample), len(KS))
                and np.all(np.isfinite(v))
                and v.min() >= 0
                and v.max() <= 1 + 1e-10
            ), label
        if scores:
            data["ndcg"] = scores
        files = {}
        for kind, arrays in data.items():
            key = part + "-" + kind + ".npz"
            save_arrays(dest / key, **arrays)
            files[key] = digest(dest / key)
        save_json(
            info,
            {
                "seal": seal,
                "role": role,
                "cohort": fold_hash(fold),
                "name": name,
                "part": part,
                "recorded": len(scores),
                "indices": indices,
                "files": files,
            },
        )
        del data, scores
        gc.collect()
        print(name, role, part, "complete", flush=True)


def read_events(name, role, parts=None):
    group = defaultdict(dict)
    seal = digest(seal_path(name))
    for part in parts or available(name, role):
        info = validate(name, role, part, seal)
        for file in info["files"]:
            key = file[len(part) + 1 : -4]
            with np.load(folder(name, role) / file) as payload:
                assert not set(payload.files) & group[key].keys(), key
                group[key].update(dict(payload))
    return group


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("--roles", nargs="+")
    parser.add_argument("--parts", nargs="+", choices=PARTS, default=PARTS)
    parser.add_argument("--trial", action="store_true")
    options = parser.parse_args()
    for label in options.roles or ROLES[options.platform]:
        run(options.platform, label, options.parts, options.trial)
