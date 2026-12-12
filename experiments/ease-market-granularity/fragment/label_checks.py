"""Independent groups, learned groups and support diagnostics on the *same* realized queries."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from cohorts import BLOCKS, RESULT, WORK, sample
from decision import open_test
from fits import load_model
from group_probe import groups_for, table_state
from scorers import cached, multiplication, queries

# isort: split
from common import digest, load, save_arrays, save_json
from exposure import Projector
from geo_cohorts import training
from metrics import paired, rank
from study import write_rows


def verify_right(w, kind):
    with np.load(cached(w, kind, "test")) as f:
        return {
            k: f[k]
            for k in f.files
            if k in {a + str(d) for d in (2, 6) for a in ("P", "M", "G", "Gfresh")}
        }


def location(block, arm):
    x = WORK / "labels" / f"{block}-{arm}.npz"
    return x, x.with_suffix(".json")


def one(block, arm):
    save, stamp = location(block, arm)
    if stamp.exists():
        assert digest(save) == load(stamp)["scores"]
        return block, arm
    sample0 = sample("test")
    n = len(sample0.ids)
    sc, codes = load_model(block, arm)
    existing = verify_right(block, arm)
    market = training("fsq")[1]
    projector = Projector(market, sc.freq)
    groups = dict(groups_for(sc, block))
    assert np.array_equal(groups["original"], codes["fixed"]) and np.array_equal(
        groups[arm], codes["fresh"]
    )
    operators = {}
    diagnostics = []
    for key, c in groups.items():
        q, g, z, strict, info = table_state(sc, c, market)
        diagnostics.append(dict(block=block, arm=arm, key=key, **info))
        operators[key] = g
        if key == arm:
            ordinary, correction, guard = q, z, strict
    outcomes = defaultdict(lambda: np.zeros(n))
    for d in (2, 6):
        for a, b, h, y in queries(sample0, d):
            p = multiplication(h, sc.positive)
            block_values = {label: p + op.score(h) for label, op in operators.items()}
            block_values["empirical"] = p + multiplication(h, sc.negative)
            block_values["own_C"] = block_values[arm] - multiplication(h, correction)
            block_values["own_Q"] = p + ordinary.score(h)
            block_values["own_strict"] = p + guard.score(h)
            for key, scores in block_values.items():
                if key in ("empirical", "original"):
                    res = projector.score(scores, y)
                    value = res[:, 0, 0]
                    outcomes["tie_" + key + str(d)][a:b] += d / 6 * res[:, 1, 0]
                else:
                    value = rank(scores, y, (100,))[:, 0]
                outcomes[key + str(d)][a:b] += d / 6 * value
        for tag, ref in (("original", "G"), ("empirical", "M"), (arm, "Gfresh")):
            np.testing.assert_allclose(
                outcomes[tag + str(d)], existing[ref + str(d)], atol=1.0e-13, rtol=0
            )
    save_arrays(save, **outcomes)
    save_json(
        stamp,
        {
            "block": block,
            "arm": arm,
            "scores": digest(save),
            "baseline": digest(cached(block, arm, "test")),
            "records": diagnostics,
        },
    )
    return block, arm


def summarize():
    stats = []
    effects = []
    for arm in ("intact", "fragmented"):
        values = defaultdict(list)
        for b in BLOCKS:
            path, meta = location(b, arm)
            record = load(meta)
            assert record["scores"] == digest(path) and record["baseline"] == digest(
                cached(b, arm, "test")
            )
            stats.extend(record["records"])
            with np.load(path) as f:
                for key, v in f.items():
                    values[key].append(v)
        for d in (2, 6):
            for left, right in (
                ("original", "empirical"),
                ("tie_original", "tie_empirical"),
                ("original", arm),
                ("intact", "fragmented"),
                ("market", "original"),
                ("market", "empirical"),
                ("original", "shuffled"),
                ("own_strict", arm),
                ("own_Q", arm),
                ("own_C", arm),
                ("shuffled", "empirical"),
                (arm, "empirical"),
            ):
                a = np.stack(values[left + str(d)])
                b = np.stack(values[right + str(d)])
                effects.append(
                    dict(
                        arm=arm,
                        depth=d,
                        lhs=left,
                        rhs=right,
                        **paired(a.mean(0), b.mean(0)),
                        low_block=np.min((a - b).mean(1)),
                        high_block=np.max((a - b).mean(1)),
                    )
                )
    write_rows(RESULT / "coherence.csv", stats)
    write_rows(RESULT / "labels.csv", effects)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    open_test()
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn")) as pool:
        todo = [pool.submit(one, b, arm) for b in BLOCKS for arm in ("intact", "fragmented")]
        for task in as_completed(todo):
            print(task.result(), flush=True)
    summarize()
