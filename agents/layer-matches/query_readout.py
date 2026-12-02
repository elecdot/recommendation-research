"""Fit a prepaid user query to the actual decoded 24-byte item table."""

import argparse
from hashlib import sha256
import json
import os

import numpy as np
import torch

from codec import byte_view
from data import ART, FROZEN, check_frozen, manifest_text, model_dir
from deployment import Portable, score_block, vectors
from depth_compile import evaluation_view
from depth_residual import FRESH, ORIGINAL
from inference import EXTERNAL, bounds
from nominate import digest, fingerprint, physical_scores
from ranking import View
from records import RESULTS, csv_file


def sources(name, seed):
    folder = model_dir(name, 3, seed)
    first = FROZEN / f"depth-source-{name}-s{seed}.json"
    second = FROZEN / f"four-compile-{name}-s{seed}.json"
    d, c = [json.loads(p.read_text())["choices"] for p in (first, second)]
    objects = {}
    for key, meta in (("raw", d["raw"]), ("pooled", d["pooled"]), ("compiler", c["compiled"])):
        obj = Portable.load(folder / meta["file"])
        assert fingerprint(obj) == meta["hash"]
        objects[key] = obj
    return objects, [digest(first), digest(second)]


def table(obj):
    query, item = vectors(obj.layout, obj.queries, obj.rows, obj.book)
    return np.hstack(query), np.hstack(item)


def global_map(item, target, weights):
    # Per-query score offsets never affect rankings.
    mean_i = np.average(item, axis=0, weights=weights)
    mean_y = np.average(target, axis=0, weights=weights)
    root = np.sqrt(weights)[:, None]
    b = (item.astype(float)-mean_i)*root
    y = (target.astype(float)-mean_y)*root
    return np.linalg.lstsq(b, y, rcond=1e-9)[0].T.astype(np.float32)


def local_queries(users, q, teacher, decoded, fitting_inventory, prior, strength, emphasis, device):
    """Per-profile ridge against fitting-only cloud candidates, using no relevance labels."""
    b, y, x = [torch.as_tensor(v, device=device) for v in (decoded, teacher, q)]
    output = np.empty((len(users), decoded.shape[1]), dtype=np.float32)
    eye = torch.eye(decoded.shape[1], device=device)
    for start in range(0, len(users), 128):
        chosen = users[start:start+128]
        ids = torch.as_tensor(np.asarray(fitting_inventory[chosen]), device=device, dtype=torch.long)
        user = torch.as_tensor(chosen, device=device, dtype=torch.long)
        base = torch.as_tensor(prior[chosen], device=device)
        rows = b[ids]
        truth = (y[ids] * x[user, None, :]).sum(dim=2)
        weights = torch.ones_like(truth)
        if emphasis:
            weights.scatter_(1, truth.topk(64, dim=1).indices, 4.)
        weights = weights / weights.sum(dim=1, keepdim=True)
        rows = rows - (weights[:, :, None]*rows).sum(dim=1, keepdim=True)
        truth = truth - (weights*truth).sum(dim=1, keepdim=True)
        residual = truth - (rows*base[:, None, :]).sum(dim=2)
        weighted = rows.transpose(1, 2) * weights[:, None, :]
        gram = weighted @ rows
        penalty = strength * gram.diagonal(dim1=1, dim2=2).mean(dim=1).clamp_min(1e-16)
        rhs = weighted @ residual[:, :, None]
        delta = torch.linalg.solve(gram + penalty[:, None, None]*eye, rhs).squeeze(2)
        output[start:start+len(chosen)] = (base + delta).cpu().numpy()
    return output


def fit(name, seed, device):
    folder = model_dir(name, 3, seed)
    path = FROZEN / f"query-refit-{name}-s{seed}.json"
    if path.is_file() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") != "1":
        return
    obj, parents = sources(name, seed)
    rawq, teacher = table(obj["raw"])
    original, decoded = table(obj["compiler"])
    assert decoded.shape[1] == 64 and obj["compiler"].rows.shape[1] == 24
    fit_inv = np.load(ART / name / "train-pool.npy", mmap_mode="r")
    groups = np.zeros(len(rawq), dtype=np.int8)
    cal, sel = [View(name, p, 256, groups) for p in ("cal", "select")]
    weights = 1 + np.bincount(cal.ids.ravel(), minlength=len(decoded))
    global_q = {
        "unchanged": original,
        "uniform": rawq @ global_map(decoded, teacher, np.ones(len(decoded))),
        "exposed": rawq @ global_map(decoded, teacher, weights),
    }
    local_rules = {f"local-{penalty}-{emphasis}": (penalty, emphasis)
                   for penalty in (0.01, 0.1, 1., 10.) for emphasis in (False, True)}
    def apply(rule, users):
        if rule in global_q:
            return global_q[rule][users]
        return local_queries(users, rawq, teacher, decoded, fit_inv, global_q["exposed"], *local_rules[rule], device)
    def pack(queries):
        return Portable(obj["compiler"].layout, byte_view(queries, "<f4"), obj["compiler"].rows)
    target = sel.metrics(physical_scores(obj["raw"], sel))["top"]
    # Score the exact query bytes in a compact view of the original selection roster.
    local_view = object.__new__(View)
    local_view.__dict__.update(sel.__dict__)
    local_view.users = np.arange(len(sel.users))
    candidates = []
    for rule in (*global_q, *local_rules):
        candidate = pack(apply(rule, sel.users))
        values = sel.metrics(physical_scores(candidate, local_view))
        overlap = (values["top"][:, :, None] == target[:, None, :]).any(axis=2).mean()
        candidates.append(dict(rule=rule, select=float(values["ndcg"].mean()), overlap=float(overlap)))
    selections = {
        "global": max((r for r in candidates if r["rule"] in global_q), key=lambda r: r["select"]),
        "selected": max(candidates, key=lambda r: r["select"]),
        "fidelity": max(candidates, key=lambda r: r["overlap"]),
    }
    cache, choices = {}, {}
    for key, rec in selections.items():
        rule = rec["rule"]
        if rule not in cache:
            candidate = pack(apply(rule, np.arange(len(rawq))))
            name_out = f"readout-{rule}.npz"
            if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") == "1":
                if fingerprint(Portable.load(folder / name_out)) != fingerprint(candidate):
                    raise ValueError("independently fitted query differs from the registered query")
            else:
                candidate.save(folder / name_out)
            assert len(candidate.block(sel.users[0], sel.ids[0])) == 7440
            cache[rule] = dict(file=name_out, hash=fingerprint(candidate), bytes=7440)
        choices[key] = dict(rec, **cache[rule])
    record = dict(dataset=name, seed=seed, parents=parents, choices=choices, all_candidates=candidates)
    content = manifest_text(record)
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE") == "1":
        if path.read_text() != content:raise ValueError("decoded-query registration changed")
    else:
        path.write_text(content)
    print(name, seed, "decoder-aware query", choices, flush=True)


def evaluate(name, seed):
    folder = model_dir(name, 3, seed)
    path = FROZEN / f"query-refit-{name}-s{seed}.json"
    check_frozen(path)
    rec = json.loads(path.read_text())
    objects, parents = sources(name, seed)
    assert rec["parents"] == parents
    for key, v in rec["choices"].items():
        val = Portable.load(folder / v["file"])
        np.testing.assert_array_equal(val.rows, objects["compiler"].rows)
        assert fingerprint(val) == v["hash"]
        objects[key] = val
    fitting = np.load(ART / name / "train-pool.npy", mmap_mode="r")
    for cohort, files in (("all256", ["candidates-test.npz", "candidates-disjoint.npz", "cloud-order-users.npz",
                                     "four-official-users.npz"]), ("inventory1024", ["candidates-test.npz"])):
        if cohort == "all256":
            view, cloud = evaluation_view(name, files)
        else:
            groups = np.zeros(len(fitting), dtype=np.int8)
            view = View(name, "test", 1024, groups)
            for field in ("users", "cloud", "ids", "truth", "counts", "inv_ideal"):
                setattr(view, field, getattr(view, field)[:4096])
            cloud = view.cloud
        present = np.stack([np.isin(items, fitting[u], assume_unique=True) for u, items in zip(view.users, view.ids)])
        scores = {k: physical_scores(v, view) for k, v in objects.items()}
        scores["cloud"] = -(np.argsort(cloud, axis=1) + 1)
        for outside in ([False, True] if cohort == "inventory1024" else [False]):
            if outside:assert ((~present).sum(axis=1) >= 10).all()
            stats = {k: view.metrics(np.where(present, -np.inf, s) if outside else s) for k, s in scores.items()}
            reference = stats["raw"]["top"]
            result = dict(users=view.users, fitting_list_fraction=present.mean(axis=1))
            for k, m in stats.items():
                result[k] = m["ndcg"]
                result["overlap-" + k] = (m["top"][:, :, None] == reference[:, None, :]).any(axis=2).mean(axis=1)
            for row in range(0, len(view.users), 997):
                for k in ("global", "selected", "fidelity"):
                    block = objects[k].block(view.users[row], view.ids[row])
                    assert len(block) == 16 + 256 + 28*view.ids.shape[1]
                    ids, s = score_block(block)
                    if outside:s[present[row]] = -np.inf
                    np.testing.assert_array_equal(ids[np.lexsort((ids, -s))[:10]], stats[k]["top"][row])
            tag = "outside1024" if outside else cohort
            np.savez_compressed(folder / f"readout-outcome-{tag}.npz", **result)
    print(name, seed, "decoder-aware profiles evaluated", flush=True)


def registration():
    tree = sha256()
    methods = candidates = 0
    for ds in EXTERNAL:
        for seed in (*ORIGINAL, *FRESH):
            path = FROZEN / f"query-refit-{ds}-s{seed}.json"
            rec = json.loads(path.read_text())
            original, parents = sources(ds, seed)
            assert rec["parents"] == parents and len(rec["all_candidates"]) == 11
            for value in rec["choices"].values():
                obj = Portable.load(model_dir(ds, 3, seed) / value["file"])
                np.testing.assert_array_equal(obj.rows, original["compiler"].rows)
                assert fingerprint(obj) == value["hash"] and value["bytes"] == 7440
                methods += 1
            candidates += len(rec["all_candidates"])
            tree.update(path.name.encode())
            tree.update(path.read_bytes())
    outcomes = len(list(ART.glob("*/L*/readout-outcome-*.npz")))
    assert outcomes == 0
    result = dict(manifests=12, candidates=candidates, verified_choices=methods, identical_item_buffers=methods,
                  test_outcomes_before_registration=outcomes, joint_sha256=tree.hexdigest())
    (RESULTS / "query-refit-registration.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


def analyze():
    rows, effects = [], []
    for cohort in ("all256", "inventory1024", "outside1024"):
        for group, seeds in (("original", ORIGINAL), ("new", FRESH)):
            cells = {}
            for ds in EXTERNAL:
                data = []
                for s in seeds:
                    with np.load(model_dir(ds, 3, s) / f"readout-outcome-{cohort}.npz") as z:
                        if data:np.testing.assert_array_equal(z["users"], data[0]["users"])
                        data.append(dict(z))
                avg = {k: np.mean([r[k] for r in data], axis=0) for k in data[0] if k != "users"}
                rows.append(dict(dataset=ds, cohort=cohort, seeds=group, users=len(avg["raw"]),
                                 **{k: v.mean() for k, v in avg.items()}))
                for key, a, b in (("raw-compiler", "raw", "compiler"), ("raw-global", "raw", "global"),
                                  ("raw-selected", "raw", "selected"), ("raw-fidelity", "raw", "fidelity"),
                                  ("selected-compiler", "selected", "compiler"), ("selected-pool", "selected", "pooled"),
                                  ("raw-pool", "raw", "pooled"), ("selected-cloud", "selected", "cloud")):
                    cells[ds, key] = avg[a] - avg[b]
            effects.extend(dict(dataset=k[0], cohort=cohort, seeds=group, contrast=k[1], **v) for k, v in bounds(cells).items())
    csv_file(RESULTS / "query-refit-quality.csv", rows)
    csv_file(RESULTS / "query-refit-paired.csv", effects)
    coverage = []
    for ds in EXTERNAL:
        proxy = np.load(ART / ds / "train-pool.npy", mmap_mode="r")
        view = View(ds, "test", 1024, np.zeros(len(proxy), dtype=np.int8))
        users, ids = view.users[:4096], view.ids[:4096]
        present = np.stack([np.isin(items, proxy[u], assume_unique=True) for u, items in zip(users, ids)])
        found = np.sum(view.truth[:4096] & ~present, axis=1)
        coverage.append(dict(dataset=ds, users=len(users), mean_proxy_fraction=float(present.mean()),
                             outer_users_with_target=float((found > 0).mean()),
                             outer_mean_target_coverage=float(np.mean(found / view.counts[:4096]))))
    csv_file(RESULTS / "query-proxy-coverage.csv", coverage)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", choices=("fit", "registration", "test", "analyze"))
    p.add_argument("--datasets", choices=EXTERNAL, nargs="+", default=list(EXTERNAL))
    p.add_argument("--seeds", type=int, nargs="+", default=[*ORIGINAL, *FRESH])
    p.add_argument("--device", choices=("cuda", "cpu"), default="cuda")
    args = p.parse_args()
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    if args.phase == "analyze":analyze()
    elif args.phase == "registration":registration()
    else:
        for name in args.datasets:
            for s in args.seeds:
                if args.phase == "fit":fit(name, s, args.device)
                else:evaluate(name, s)
