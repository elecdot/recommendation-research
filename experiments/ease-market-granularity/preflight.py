"""Independent audit of score implementations on validation only. The sandbox of the tests is disjoint."""

import argparse
from collections import defaultdict

import numpy as np
from common import CACHE, KS, OUT, load, new_fold, save_json
from context import TASKS, context, development
from contrasts import JOINT, MAIN, TRANSFER, manual
from dry_run import fixture
from external_masks import evaluate as masks
from incidence import Factorized
from inference import summarize
from operating import score_positions
from readout import AUDIT, available, deployed, folder
from sealed import training_identity


def trial_summary():
    root = folder("yelp", "development")
    package = defaultdict(dict)
    for part in available("yelp", "development"):
        rec = load(root / (part + ".json"))
        for file in rec["files"]:
            with np.load(root / file) as f:
                kind = file[len(part) + 1 : -4]
                assert not set(f.files) & package[kind].keys()
                package[kind].update(dict(f))
    summarize("yelp", "development", package, CACHE / "yelp/trial-summary")


def small_oracle(name):
    ctx = context(name)
    hist = development(name, "validation")
    fold = new_fold(hist.h[:48], hist.y[:48])
    values = fixture(name)
    values.update(masks(ctx, fold))
    values.update(manual(values))
    endpoints = {r for _, left, right in (*MAIN, *TRANSFER, *JOINT) for r in (left, right)}
    unresolved = endpoints - set(values)
    errors = {}
    for key in sorted(unresolved | set(AUDIT)):
        if key == "unpruned_tuned" or (
            key in ("common_nplus_extra", "ref_nplus_extra") and name == "yelp"
        ):
            continue
        if key in values:
            continue
        model = deployed(name, key)
        ids, _t, _scratch, score = model.predict(fold.h, max(KS), True)
        np.testing.assert_array_equal(ids, np.argsort(-score, axis=1, kind="stable")[:, : max(KS)])
        assert np.isneginf(score[fold.h.nonzero()]).all()
        values[key] = score_positions(ids, fold, KS)[0]
        if "ref_" + key in values:
            errors[key] = float(np.max(abs(values[key] - values["ref_" + key])))
    for label in ("degree", "centered"):
        key = "degree_best" if label == "degree" else "ease_centered_128"
        errors[key] = float(np.max(abs(values[key] - values["relay_" + label + "_base"])))
    errors["graph"] = float(np.max(abs(values["graph_walk"] - values["walk_first"])))
    errors["expansion"] = float(
        np.max(abs(values["walk_centered_best"] - values["walk_hard_held"]))
    )
    assert endpoints - set(values) == (
        {"unpruned_tuned", "common_nplus_extra", "ref_nplus_extra"}
        if name == "yelp"
        else {"unpruned_tuned"}
    )
    print(name, "oracle", errors, flush=True)
    assert len(training_identity(name)["x"]) == 64
    return errors


def exact_incidence():
    # The smallest examples explicitly exercise diagonal removal, mass scaling and zero ties.
    from incidence import encode
    from scipy import sparse

    n = 540
    rng = np.random.default_rng(18931)
    x = np.zeros((21, n), dtype=np.float32)
    for u in range(16):
        x[u, rng.choice(70, 4, False)] = 1
    x[16, [1, 2, 3]] = 1
    x[17, 33] = 1
    x[18, 500] = 1
    x[19, [1, 2]] = 1
    x[20, [2, 4]] = 1
    h = np.zeros((6, n), dtype=np.float32)
    h[1, 500] = 1
    h[2, 510] = 1
    h[3, [1, 2]] = 1
    h[4, 1] = 1
    h[5, [2, 3, 4]] = 1
    x = sparse.csr_matrix(x)
    for mode, cap in (("hard", 128), ("hard", 1), ("all", 0), ("static", 3)):
        blob = encode(x, 0, 0, dict(mode=mode, count=cap, **{"lambda": 2.0, "nu": 0.5}))
        w = (x.T @ x).toarray()
        np.fill_diagonal(w, 0)
        w /= blob["scalars"][1]
        p = h @ w
        if mode == "static":
            o = w.copy()
            np.put_along_axis(o, np.argsort(-o, axis=1, kind="stable")[:, cap:], 0, axis=1)
            v = h @ o
        else:
            v = p.copy()
            if cap:
                np.put_along_axis(v, np.argsort(-v, axis=1, kind="stable")[:, cap:], 0, axis=1)
        g = (x.getnnz(axis=0) / x.nnz) @ w
        ref = p + 2 * (v @ w) - 0.5 * v.sum(1)[:, None] * g
        ids, _, _, scores = Factorized(blob).predict(sparse.csr_matrix(h), raw=True)
        keep = h == 0
        np.testing.assert_allclose(scores[keep], ref[keep], atol=1e-6, rtol=1e-5)
        np.testing.assert_array_equal(np.argsort(-scores, axis=1, kind="stable")[:, :100], ids)
        assert not scores[:3][keep[:3]].any()
    print(
        "Isolated, cold, tied, seen and empty cases match off-diagonal dense scoring.", flush=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", choices=(*TASKS, "prior"))
    args = parser.parse_args()
    exact_incidence()
    for n in args.names:
        if n == "prior":
            trial_summary()
        else:
            err = small_oracle(n)
            save_json(OUT / n / "preflight.json", {"n": 48, "maximum_individual_gap": err})
