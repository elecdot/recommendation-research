"""Compile the nominated CPU rankers, then verify scores on validation histories."""

import argparse
import time

from common import CACHE, OUT, digest, load, save_json
from context import TASKS, context, development
from operating import compile_rule, nominees, record_id, score_positions
from serving import Runtime, quantize
from study import write_rows
from supplement import CITY, CORRECTED, G, cost_proxy, make

# Measure all these representations in both float32 and signed int8 per sparse row.
QUANTIZED = (
    "P",
    "full",
    "background",
    G,
    CORRECTED,
    CITY,
    "own_tuned",
    "graph_walk",
    "graph_compact_walk",
    "ease_centered_128",
    "ease_centered_best",
    "walk_centered_best",
    "matched:rows",
)


def prices(name, kind):
    return OUT / name / "prices" / (kind.replace(":", "-") + ".json")


def price(name, label, model, selection, folder, seconds, valid):
    time.monotonic()
    ids, _, scratch, _ = model.predict(valid.h, 100)
    score, _ = score_positions(ids, valid, (100,))
    path = folder / (label.replace(":", "-") + ".npz")
    model.save(path)
    stored = Runtime.read(path)
    assert record_id(stored.arrays) == record_id(model.arrays)
    row = {
        "label": label,
        "payload_bytes": model.payload(),
        "file_bytes": path.stat().st_size,
        "scratch_bytes": int(scratch),
        "valid_ndcg100": float(score.mean()),
        "compile_seconds": seconds,
        "file_sha256": digest(path),
        "specification": selection,
    }
    save_json(prices(name, label), row)
    print(name, label, model.payload(), round(float(score.mean()), 7), flush=True)
    return row


def run(name, subset=None):
    ctx = context(name)
    valid = development(name, "validation")
    folder = CACHE / name / "packed"
    fleet = nominees(name)
    budget = cost_proxy(make(ctx, G, None))
    for label, rule in fleet.items():
        if subset and label not in subset:
            continue
        if prices(name, label).exists():
            info = load(prices(name, label))
            if info["specification"] != rule:
                raise RuntimeError(f"Frozen choice changed: {label}")
            if label not in QUANTIZED or prices(name, label + "-int8").exists():
                continue
        start = time.monotonic()
        blob = compile_rule(ctx, rule, budget)
        model = Runtime(blob)
        elapsed = time.monotonic() - start
        price(name, label, model, rule, folder, elapsed, valid)
        if label in QUANTIZED:
            start = time.monotonic()
            packed = Runtime(quantize(blob))
            price(
                name,
                label + "-int8",
                packed,
                {**rule, "int8": True},
                folder,
                elapsed + time.monotonic() - start,
                valid,
            )
            del packed
        del model, blob
    if subset:
        return
    base = load(prices(name, "background"))["payload_bytes"]
    full = load(prices(name, "full"))["payload_bytes"]
    rows = []
    for key in [*fleet, *(k + "-int8" for k in QUANTIZED)]:
        r = load(prices(name, key))
        path = folder / (key.replace(":", "-") + ".npz")
        assert r["file_sha256"] == digest(path)
        row = {k: v for k, v in r.items() if k != "specification"}
        row["bytes_vs_degree"] = row["payload_bytes"] - base
        row["bytes_over_full"] = row["payload_bytes"] / full
        row["budget_fraction"] = ""
        row["within_budget"] = ""
        if key.startswith(("prune:", "exceptions:")):
            frac = float(key.split(":")[2])
            row["budget_fraction"] = frac
            row["within_budget"] = int(
                row["bytes_vs_degree"] <= 6 * round(frac * ctx.sc.negative.nnz)
            )
        rows.append(row)
    write_rows(OUT / name / "models.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    parser.add_argument("--only", nargs="+")
    args = parser.parse_args()
    run(args.platform, args.only)
