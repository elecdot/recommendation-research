"""Local grid spacing sensitivity using only the original screen users of each world."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product
from multiprocessing import get_context

import numpy as np
from common import (
    array_hash,
    digest,
    fold_hash,
    load,
    local_sources,
    save_arrays,
    save_json,
)
from range_rank import evaluate, kernel
from ranking import Scorer
from scoring import library
from screen import pick
from tables import degree_reference
from worlds import BANKS, RESULT, SIZE, WORK, cohort, screen_sources, training


def local(x):
    return {x + u * 0.25 * max(1, abs(x)) for u in (-1, -0.5, 0, 0.5, 1)}


def neighborhood(primary):
    grid = set()
    for label in ("degree", "full"):
        a, c, _ = primary[label]
        grid.update(product(local(a), local(c), {0.0} | local(primary["full"][2])))
    return grid


def search(world):
    lock = load(RESULT / "screen-lock.json")
    assert screen_sources() == lock["source"]
    sc, fold = Scorer(*training(world)), cohort(world, "screen")
    records = {}
    for name in BANKS:
        key = f"{world:02d}-{name}.json"
        source = RESULT / "screen" / key
        table = degree_reference(sc, name)
        archive = WORK / str(world) / f"screen-{name}.npz"
        assert digest(source) == lock["screens"][key]
        original = load(source)
        assert original["table_sha256"] == array_hash(table)
        assert original["fold"] == fold_hash(fold)
        assert original["empirical_sha256"] == array_hash(
            sc.negative.indptr, sc.negative.indices, sc.negative.data
        )
        assert digest(archive) == original["scores_sha256"]
        scale = original["scale"]
        old = original["selection"]["primary"]
        with np.load(archive) as dataset:
            scored = {tuple(r): float(v) for r, v in zip(dataset["rules"], dataset["scores"])}
        assert len(scored) == 4338 and all(tuple(old[k]) in scored for k in ("degree", "full"))
        more = sorted(neighborhood(old) - scored.keys())
        values = evaluate(sc, fold, table, scale, more)[0][:, 0]
        scored.update({r: float(v) for r, v in zip(more, values)})
        winner = pick(scored)
        a, c, _ = winner["degree"]
        bs = sorted(
            {b for x, y, b in scored if (x, y) == (a, c)}
            | local(old["direct"])
            | {winner["full"][2]}
        )
        native = evaluate(sc, fold, table, scale, [(a, c * scale, b) for b in bs], native=True)[0][
            :, 0
        ]
        j = max(range(len(bs)), key=lambda k: (native[k], -abs(bs[k])))
        dest = WORK / str(world) / f"local-{name}.npz"
        save_arrays(dest, rules=np.array(more), scores=values)
        records[key] = dict(
            **winner,
            direct=bs[j],
            extra_count=len(more),
            scores_sha256=digest(dest),
            grid_b=bs,
            direct_scores=native.tolist(),
        )
        for label in ("degree", "full"):
            records[key][label + "_gain"] = scored[tuple(winner[label])] - scored[tuple(old[label])]
            assert records[key][label + "_gain"] >= 0
    return records


def run(workers):
    kernel()
    library()
    records = {}
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as executor:
        jobs = [executor.submit(search, w) for w in range(SIZE + 1)]
        for job in as_completed(jobs):
            r = job.result()
            records.update(r)
            print([(k, v["degree"], v["full"], v["direct"]) for k, v in r.items()], flush=True)
    assert len(records) == (SIZE + 1) * len(BANKS)
    save_json(
        RESULT / "local-lock.json",
        {
            "screen_lock": digest(RESULT / "screen-lock.json"),
            "source": local_sources("local_search.py"),
            "selection": dict(sorted(records.items())),
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    run(parser.parse_args().workers)
