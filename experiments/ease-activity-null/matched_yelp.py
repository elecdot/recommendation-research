"""Replay the real Yelp development comparison with the four terminal degree tables."""

import argparse
import json

import numpy as np
from chain_stability import ARCHIVE, CHAINS
from nulls import OUT
from pure_null import score_world
from ranking import Scorer, validation_cohorts
from study import write_rows


def main(length):
    sc = Scorer()
    tables = []
    provenance = []
    for seed in CHAINS:
        with np.load(ARCHIVE / f"{seed}-{length}.npz") as saved:
            np.testing.assert_array_equal(saved["degree"], sc.degree)
            tables.append(saved["mean"])
            provenance.append(json.loads(str(saved["metadata"]))["graph_sha256"])
    result, _ = score_world(sc, *validation_cohorts(), np.mean(tables, axis=0))
    dest = OUT / "matched-yelp"
    for field in ("choices", "effects", "grid"):
        write_rows(dest / f"{field}.csv", result[field])
    (dest / "run.json").write_text(json.dumps(
        {"scale":result["scale"],"reference_length":length,"reference_graphs":provenance},
        indent=2) + "\n")
    print([r for r in result["effects"] if r["k"] == 100], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, required=True)
    main(parser.parse_args().length)
