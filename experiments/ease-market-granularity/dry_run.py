"""Exercise every analytical readout on known development rows before opening any labels."""

import argparse

import numpy as np
from common import OUT, load, new_fold
from context import TASKS, context, development
from exposure import check
from matching import evaluate
from native_scores import expanded, relay, structural
from response_checks import additions, paired_blocks, users
from stress import assessment
from two_sides import check as check_blocks


def fixture(name):
    ctx = context(name)
    valid = development(name, "validation")
    fold = new_fold(valid.h[:48], valid.y[:48])
    values, projected = structural(ctx, fold)
    values.update(expanded(ctx, fold))
    values.update(relay(ctx, fold))
    values.update(users(ctx, fold))
    values.update(evaluate(ctx, fold))
    scores, parts, statistics = additions(ctx, fold)
    values.update(scores)
    values.update(paired_blocks(ctx, fold))
    values.update(assessment(ctx, fold))
    for key, a in values.items():
        assert a.shape == (48, 3) and np.isfinite(a).all() and np.max(a) < 1.00001, key
    print(name, len(values), len(projected), len(parts), len(statistics), flush=True)
    for label in ("ease", "walk"):
        np.testing.assert_allclose(
            scores[label + "_hard_held"][:, 1],
            parts[label + "_hard_held"][:, 0, 0],
            atol=2e-13,
            rtol=0,
        )
    for label in ("degree", "centered"):
        result = load(OUT / name / "propagation" / f"restore-{label}.json")
        if result["winner"]["b"] == 0:
            np.testing.assert_array_equal(
                values["relay_" + label + "_winner"], values["relay_" + label + "_base"]
            )
    return values


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+", choices=TASKS)
    check()
    check_blocks()
    for n in parser.parse_args().names:
        fixture(n)
