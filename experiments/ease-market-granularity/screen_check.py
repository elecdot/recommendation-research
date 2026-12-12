"""Numerical replay of the two real Yelp screens with a controlled BLAS thread count."""

import argparse
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from common import OUT, digest, load, save_arrays, save_json
from ranking import Scorer
from tables import degree_reference
from worlds import RESULT, WORK, cohort, screen_model, screen_sources, training


def compare(bank):
    original = load(RESULT / "screen" / f"00-{bank}.json")
    assert original["source"] == screen_sources()
    sc = Scorer(*training(0))
    first = cohort(0, "screen")
    ref = degree_reference(sc, bank)
    selection, scores = screen_model(sc, first, ref, sc.scale(ref))
    path = WORK / "0" / f"screen-{bank}.npz"
    assert digest(path) == original["scores_sha256"]
    with np.load(path) as f:
        original_values = f["scores"]
        np.testing.assert_array_equal(f["rules"], np.array(list(scores)))
    change = np.array(list(scores.values())) - original_values
    assert all(
        selection["selection"][k][label] == original["selection"][k][label]
        for k in ("primary", "tail")
        for label in ("full", "degree", "direct")
    )
    with TemporaryDirectory() as tmp:
        p = Path(tmp) / "scores.npz"
        save_arrays(
            p, rules=np.asarray(list(scores), np.float64), scores=np.asarray(list(scores.values()))
        )
        obj = {**original, **selection, "scores_sha256": digest(p)}
        save_json(p.with_suffix(".json"), obj)
        data = digest(p.with_suffix(".json"))
    r = {
        "bank": bank,
        "blas": os.getenv("OPENBLAS_NUM_THREADS"),
        "omp": os.getenv("OMP_NUM_THREADS"),
        "grid": len(change),
        "differences": int((change != 0).sum()),
        "max": float(abs(change).max()),
        "mean": float(abs(change).mean()),
        "field_changes": [k for k, v in json.loads(json.dumps(obj)).items() if v != original[k]],
        "replay": data,
        "original": digest(RESULT / "screen" / f"00-{bank}.json"),
        "selection_match": True,
    }
    save_json(OUT / f"numerical-screen-{bank}-{r['blas']}.json", r)
    print(r, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", choices=("pilot", "margins"))
    for name in parser.parse_args().names:
        compare(name)
