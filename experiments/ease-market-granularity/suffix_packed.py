"""Replay precisely the sealed suffix roster; load omitted FP32 lists for int8 diagnostics only.

The frozen readout omits matched:rows on this role, but uses its top 100 to
measure list changes for matched:rows-int8. No new score enters the evaluation.
"""

from pathlib import Path

import numpy as np
from common import KS, array_hash, digest, fold_hash, save_arrays, save_json
from context import context
from operating import score_positions
from package_models import QUANTIZED
from readout import AUDIT, MATCH, REACH, deployed, fleet, folder, validate
from response_checks import compare_lists, contribution
from sealed import open_role, seal_path, verify


def run():
    name, role = "fsq", "suffix"
    record = verify(name)
    seal = digest(seal_path(name))
    fold = open_role(name, role, True)
    dest = folder(name, role)
    if (dest / "packed.json").is_file():
        validate(name, role, "packed", seal)
        return
    keys = fleet(name, role)
    absent = {key[:-5] for key in keys if key.endswith("-int8")} - set(keys)
    assert len(keys) == 67 and absent == {"matched:rows"} and absent <= set(record["labels"])
    # Reference only, never scored against a target.
    tables = {key: deployed(name, key).predict(fold.h, 100)[0] for key in sorted(absent)}
    ctx = context(name)
    product = (ctx.encoder.x.T @ ctx.encoder.x).tocsr()
    product.setdiag(0.0)
    product.eliminate_zeros()
    direct = (fold.h @ product).tocsr()
    del product
    audit = dest / "sample-rankings"
    events, recalls, reach, comparisons, indices, checked = {}, {}, {}, {}, {}, {}
    for i, key in enumerate(keys):
        model = deployed(name, key)
        ids = model.predict(fold.h, max(KS))[0]
        n, r = score_positions(ids, fold, KS)
        assert (
            n.shape == (len(fold.sample), len(KS))
            and np.all(np.isfinite(n))
            and n.min() >= 0
            and n.max() <= 1.0 + 1e-10
        )
        events[key], recalls[key] = n, r
        indices[key] = array_hash(ids)
        if key in REACH:
            u = contribution(fold, ids, direct)
            np.testing.assert_allclose(u[:, 0] + u[:, 1], n[:, 1], atol=2.0e-13, rtol=0)
            reach[key] = u
        if key in MATCH or key in QUANTIZED:
            tables[key] = ids[:, :100].copy()
        if key.startswith("incidence_"):
            comparisons[key] = compare_lists(ids[:, :100], tables[key[len("incidence_") :]])
        if key.endswith("-int8"):
            comparisons[key] = compare_lists(ids[:, :100], tables[key[:-5]])
        if key in AUDIT or key.startswith("incidence_"):
            file = audit / (key.replace(":", "-") + ".npz")
            if file.exists():
                with np.load(file) as old:
                    np.testing.assert_array_equal(old["ids"], ids[:128])
                checked[key] = digest(file)
            else:
                save_arrays(file, ids=ids[:128])
        if i % 10 == 0:
            print("suffix", i + 1, "of", len(keys), flush=True)
        del model, ids
    assert list(events) == keys and not absent.intersection(indices)
    files = {}
    for k, arrays in (
        ("ndcg", events),
        ("recall", recalls),
        ("reach", reach),
        ("membership", comparisons),
    ):
        file = dest / f"packed-{k}.npz"
        save_arrays(file, **arrays)
        files[file.name] = digest(file)
    save_json(
        dest / "packed.json",
        {
            "seal": seal,
            "role": role,
            "cohort": fold_hash(fold),
            "name": name,
            "part": "packed",
            "recorded": len(events),
            "indices": indices,
            "files": files,
            "driver": digest(Path(__file__)),
            "list_only": sorted(absent),
            "matched_previous_sample_rankings": checked,
        },
    )
    validate(name, role, "packed", seal)
    print("All originally named scores saved. Verified previous samples", len(checked), flush=True)


if __name__ == "__main__":
    run()
