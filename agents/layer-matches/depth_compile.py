"""Compile the transmitted four-depth exception and isolate its item-only residual."""

import argparse
from hashlib import sha256
import json
import os

import numpy as np
from scipy import sparse

from cloud_fusion import decode_fusion, fusion, inverse_rank, issued, preference
from codec import BY_RATE
from data import ART, FROZEN, check_frozen, labels_at, manifest_text, model_dir, role_users
from deployment import Portable, score_block, vectors
from depth_residual import FRESH, ORIGINAL
from extended import binary_single, compile_score
from inference import EXTERNAL, bounds
from nominate import digest, fingerprint, physical_scores
from postcompile import exposure_corrections
from ranking import DISCOUNTS, ROT, View, dot_at
from records import RESULTS, csv_file
from retrieval import top_ids


def read_sources(name, seed):
    path = FROZEN / f"depth-source-{name}-s{seed}.json"
    record = json.loads(path.read_text())
    folder = model_dir(name, 3, seed)
    objects = {}
    for key in ("raw", "pooled", "fixed-item-predicted"):
        choice = record["choices"][key]
        obj = Portable.load(folder / choice["file"])
        assert fingerprint(obj) == choice["hash"]
        objects[key] = obj
    raw, predicted = objects["raw"], objects["fixed-item-predicted"]
    np.testing.assert_array_equal(raw.queries, predicted.queries)
    qs, ys = vectors(raw.layout, raw.queries, raw.rows, raw.book)
    _, ps = vectors(predicted.layout, predicted.queries[:1], predicted.rows, predicted.book)
    return objects, np.hstack(qs), np.hstack(ys), np.hstack(ps), path


def query_mean(name, query):
    active = np.diff(sparse.load_npz(ART / name / "fit.npz").indptr) > 0
    return np.mean(query[active], axis=0, dtype=np.float64)


def fit(name, seed):
    folder = model_dir(name, 3, seed)
    destination = FROZEN / f"four-compile-{name}-s{seed}.json"
    if destination.exists() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") != "1":
        return
    objects, q, items, predicted, source = read_sources(name, seed)
    bias = ((items - predicted) @ query_mean(name, q)).astype(np.float32)
    roles = np.load(ART / name / "roles.npy")
    cal, select = [View(name, part, 256, np.zeros_like(roles)) for part in ("cal", "select")]
    freq = 1 + np.bincount(cal.ids.ravel(), minlength=len(items))
    anchors = np.random.default_rng(7111).permutation(np.flatnonzero(roles == 0))[:4096]
    inventory = np.load(ART / name / "train-pool.npy", mmap_mode="r")[anchors]
    choices, catalog = {}, []
    for key in ("compiled", "bias-compiled"):
        if key == "compiled":
            left, right = q, items
        else:
            left = np.column_stack((q, np.ones(len(q), dtype=np.float32)))
            right = np.column_stack((predicted, bias))
        for weighting in ("uniform", "exposed"):
            u, i, lost = compile_score(left, right, freq if weighting == "exposed" else None)
            corrected = exposure_corrections(u, i, left, right, anchors, inventory)
            for correction, table in zip(("plain", "ridge025", "ridge2"), [i, *corrected]):
                for rot in (0, 1):
                    uq, it = (u @ ROT, table @ ROT) if rot else (u, table)
                    for kind in BY_RATE[24]:
                        obj = binary_single(uq, it, kind)
                        value = select.metrics(physical_scores(obj, select))["ndcg"].mean()
                        size = len(obj.block(select.users[0], select.ids[0]))
                        assert size == 7440
                        row = dict(family=key, weighting=weighting, correction=correction,
                                   rotation=rot, codec=kind, select=float(value), bytes=size, lost=lost)
                        catalog.append(row)
                        if key not in choices or value > choices[key]["select"]:
                            choices[key] = dict(row, file=f"four-{key}.npz", hash=fingerprint(obj))
                            objects[key] = obj
        archive = folder / choices[key]["file"]
        if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") == "1":
            if fingerprint(Portable.load(archive)) != choices[key]["hash"]:
                raise ValueError("independently fitted item packet differs from the registered packet")
        else:
            objects[key].save(archive)
    rules = {}
    for key in ("raw", "pooled", "compiled", "bias-compiled"):
        obj = objects[key]
        cloud_cal = np.argsort(cal.cloud, axis=1) + 1
        cloud_select = np.argsort(select.cloud, axis=1) + 1
        rule = preference(cal, cloud_cal, inverse_rank(physical_scores(obj, cal)))
        score = physical_scores(obj, select)
        blended = fusion(cloud_select, inverse_rank(score), rule)
        rules[key] = dict(rule=rule, standalone=float(select.metrics(score)["ndcg"].mean()),
                          blended=float(select.metrics(blended)["ndcg"].mean()))
    rivals = ("pooled", "compiled", "bias-compiled")
    record = dict(dataset=name, seed=seed, parent=digest(source), choices=choices, all_candidates=catalog,
                  rules=rules, best_standalone=max(rivals, key=lambda k: rules[k]["standalone"]),
                  best_blended=max(rivals, key=lambda k: rules[k]["blended"]))
    content = manifest_text(record)
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") == "1":
        if destination.read_text() != content:
            raise ValueError("four-depth compiler nomination changed")
    else:
        destination.write_text(content)
    print(name, seed, "four-depth compilers", choices["compiled"], flush=True)


def inventories(name):
    directory = ART / name
    fit, val, test = [sparse.load_npz(directory / f"{p}.npz") for p in ("fit", "val", "test")]
    used = [role_users(name, "stop", val, 768)]
    for part in ("cal", "select"):
        with np.load(directory / f"candidates-{part}.npz") as z:
            used.append(z["users"])
    users = np.concatenate(used)
    users = users[test[users].getnnz(axis=1) > 0]
    assert len(np.unique(users)) == len(users)
    for f in ("candidates-test.npz", "candidates-disjoint.npz", "cloud-order-users.npz"):
        with np.load(directory / f) as z:
            assert not np.intersect1d(users, z["users"]).size
    seen = fit + val
    with np.load(directory / "cloud.npz") as z:
        u, i = z["user"], z["item"]
    ranks = []
    for start in range(0, len(users), 96):
        batch = users[start:start+96]
        scores = u[batch] @ i.T
        r, c = seen[batch].nonzero()
        scores[r, c] = -np.inf
        ranks.append(top_ids(scores, 256))
    np.savez(directory / "four-official-users.npz", users=users, rank=np.vstack(ranks))
    print(name, "previously unused official targets", len(users), flush=True)


def registration():
    h = sha256()
    candidates = packets = 0
    for ds in EXTERNAL:
        for seed in (*ORIGINAL, *FRESH):
            folder = model_dir(ds, 3, seed)
            path = FROZEN / f"four-compile-{ds}-s{seed}.json"
            data = json.loads(path.read_text())
            assert data["parent"] == digest(FROZEN / f"depth-source-{ds}-s{seed}.json")
            assert len(data["all_candidates"]) == 96
            assert all(row["bytes"] == 7440 for row in data["all_candidates"])
            for choice in data["choices"].values():
                assert fingerprint(Portable.load(folder / choice["file"])) == choice["hash"]
                packets += 1
            candidates += len(data["all_candidates"])
            h.update(path.name.encode())
            h.update(path.read_bytes())
    outcomes = len(list(ART.glob("*/L*/four-outcome-*.npz")))
    assert outcomes == 0
    summary = dict(manifests=12, candidates=candidates, verified_compiled_packets=packets,
                   test_outcomes_before_registration=outcomes, joint_sha256=h.hexdigest())
    (RESULTS / "four-compile-registration.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(summary, flush=True)


def evaluation_view(name, files):
    users, ranks = [], []
    for f in files:
        with np.load(ART / name / f) as z:
            users.append(z["users"])
            ranks.append(z["rank"][:, :256])
    view = object.__new__(View)
    view.users, cloud = np.concatenate(users), np.vstack(ranks)
    assert len(view.users) == len(np.unique(view.users))
    view.ids = np.sort(cloud, axis=1)
    truth = sparse.load_npz(ART / name / "test.npz")
    view.counts = truth[view.users].getnnz(axis=1)
    view.truth = labels_at(truth, view.users, view.ids)
    view.inv_ideal = 1 / np.cumsum(DISCOUNTS)[view.counts.clip(1, 10)-1]
    return view, cloud


def evaluate(name, seed):
    folder = model_dir(name, 3, seed)
    path = FROZEN / f"four-compile-{name}-s{seed}.json"
    check_frozen(path)
    rec = json.loads(path.read_text())
    objects, q, items, predicted, source = read_sources(name, seed)
    assert rec["parent"] == digest(source)
    for key, choice in rec["choices"].items():
        obj = Portable.load(folder / choice["file"])
        assert fingerprint(obj) == choice["hash"]
        objects[key] = obj
    bias = (items - predicted) @ query_mean(name, q)
    uq, it, _ = compile_score(q, items)
    cohorts = dict(reserved=["four-official-users.npz"], fresh=["cloud-order-users.npz"],
                   earlier=["candidates-test.npz", "candidates-disjoint.npz"])
    for cohort, files in cohorts.items():
        view, cloud = evaluation_view(name, files)
        crank = np.argsort(cloud, axis=1) + 1
        score = {}
        for key, obj in objects.items():
            score[key] = physical_scores(obj, view)
            if key not in rec["rules"]:
                continue
            rule = rec["rules"][key]["rule"]
            blend = fusion(crank, inverse_rank(score[key]), rule)
            score["blend-" + key] = blend
            for row in range(0, len(cloud), 719):
                b = obj.block(view.users[row], view.ids[row])
                assert len(b) == 7440
                ids, values = score_block(b)
                np.testing.assert_array_equal(ids[np.lexsort((ids, -values))[:10]],
                                              view.ids[row, np.argsort(-score[key][row], kind="stable")[:10]])
                ids, values = decode_fusion(issued(obj, view.users[row], cloud[row], rule))
                np.testing.assert_array_equal(ids[np.lexsort((ids, -values))[:10]],
                                              view.ids[row, np.argsort(-blend[row], kind="stable")[:10]])
        score["cloud"] = -crank
        score["rank64-float"] = dot_at(uq[view.users].astype(float), it.astype(float), view.ids)
        score["bias-only-added"] = score["fixed-item-predicted"] + bias[view.ids]
        score["personal-only-added"] = score["raw"] - bias[view.ids]
        score["selected-rival"] = score[rec["best_standalone"]]
        score["selected-blend-rival"] = score["blend-" + rec["best_blended"]]
        result = dict(users=view.users)
        reference = view.metrics(score["raw"])["top"]
        for key, values in score.items():
            met = view.metrics(values)
            result[key] = met["ndcg"]
            if key in ("compiled", "rank64-float", "fixed-item-predicted", "bias-only-added"):
                result["overlap-" + key] = (met["top"][:, :, None] == reference[:, None, :]).any(axis=2).mean(axis=1)
        residual = score["raw"] - score["fixed-item-predicted"]
        centered = residual - residual.mean(axis=1, keepdims=True)
        b = bias[view.ids]
        b -= b.mean(axis=1, keepdims=True)
        result["residual-ms"] = (centered**2).mean(axis=1)
        result["bias-ms"] = (b**2).mean(axis=1)
        result["personal-ms"] = ((centered-b)**2).mean(axis=1)
        result["cross-ms"] = (2*b*(centered-b)).mean(axis=1)
        np.testing.assert_allclose(result["residual-ms"], result["bias-ms"] + result["personal-ms"] + result["cross-ms"])
        np.savez_compressed(folder / f"four-outcome-{cohort}.npz", **result)
    print(name, seed, "specific score and residual evaluated", flush=True)


CONTRASTS = {
    "raw-pool": ("raw", "pooled"), "raw-compiled": ("raw", "compiled"),
    "raw-bias-compiled": ("raw", "bias-compiled"), "raw-selected": ("raw", "selected-rival"),
    "raw-cloud": ("raw", "cloud"), "blended-raw-rival": ("blend-raw", "selected-blend-rival"),
    "raw-rank64-float": ("raw", "rank64-float"), "raw-predicted": ("raw", "fixed-item-predicted"),
    "bias-increment": ("bias-only-added", "fixed-item-predicted"),
    "personal-increment": ("personal-only-added", "fixed-item-predicted"),
    "personal-given-bias": ("raw", "bias-only-added"),
}


def analyze():
    levels, effects = [], []
    for cohort in ("reserved", "fresh", "earlier"):
        for group, seeds in (("original", ORIGINAL), ("new", FRESH)):
            cells = {}
            for name in EXTERNAL:
                runs = []
                for seed in seeds:
                    with np.load(model_dir(name, 3, seed) / f"four-outcome-{cohort}.npz") as z:
                        if runs:
                            np.testing.assert_array_equal(z["users"], runs[0]["users"])
                        runs.append(dict(z))
                avg = {k: np.mean([r[k] for r in runs], axis=0) for k in runs[0] if k != "users"}
                levels.append(dict(cohort=cohort, seeds=group, dataset=name, users=len(avg["raw"]),
                                   **{k: v.mean() for k, v in avg.items()}))
                for tag, (a, b) in CONTRASTS.items():
                    cells[name, tag] = avg[a] - avg[b]
            effects.extend(dict(cohort=cohort, seeds=group, dataset=k[0], contrast=k[1], **v)
                           for k, v in bounds(cells).items())
    csv_file(RESULTS / "four-compile-quality.csv", levels)
    csv_file(RESULTS / "four-compile-paired.csv", effects)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("fit", "inventories", "registration", "test", "analyze"))
    parser.add_argument("--datasets", choices=EXTERNAL, nargs="+", default=list(EXTERNAL))
    parser.add_argument("--seeds", type=int, nargs="+", default=[*ORIGINAL, *FRESH])
    args = parser.parse_args()
    if args.phase == "analyze":
        analyze()
    elif args.phase == "registration":
        registration()
    else:
        for dataset in args.datasets:
            if args.phase == "inventories":
                inventories(dataset)
            else:
                for s in args.seeds:
                    (fit if args.phase == "fit" else evaluate)(dataset, s)
