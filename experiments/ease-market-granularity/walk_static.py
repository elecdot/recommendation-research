"""Same row-prefix alternatives for the development-only direct graph challenge."""

import argparse

from common import OUT, array_hash, fold_hash, load, save_json
from context import TASKS, context, development
from pivot_calibration import choose
from pivots import STATIC_VALUES, get_operator


def run(name):
    ctx = context(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    op = get_operator(ctx, "walk")
    signature = array_hash(op.indptr, op.indices, op.data)
    folds = [fold_hash(screen), fold_hash(valid)]
    for cap in STATIC_VALUES:
        path = OUT / name / "propagation" / f"walk-static-{cap}.json"
        if path.exists():
            recorded = load(path)
            assert recorded["operator_sha256"] == signature and recorded["folds"] == folds
            continue
        result = choose(ctx, screen, valid, op, "walk", "static", cap)
        result.update(operator_sha256=signature, folds=folds)
        save_json(path, result)
        print(name, cap, result["winners"]["centered"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    run(parser.parse_args().platform)
