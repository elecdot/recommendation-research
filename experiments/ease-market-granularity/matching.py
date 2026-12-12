"""Give the development-best plain positive EASE the same eight finite depths as the direct walk."""

import argparse

import numpy as np
from common import KS, OUT, array_hash, fold_hash, load, save_json
from context import TASKS, context, development, training_model
from metrics import rank
from pivot_calibration import choose
from pivots import T_VALUES, Propagation
from study import write_rows


def operator(name):
    ridge = load(OUT / name / "chosen-ease.json")["positive"]["ridge"]
    p = training_model(name, ridge).maximum(0)
    p.eliminate_zeros()
    return p, ridge


def select(name):
    ctx = context(name)
    p, ridge = operator(name)
    signature = array_hash(p.indptr, p.indices, p.data)
    screen, valid = development(name, "screen"), development(name, "validation")
    selection = []
    for t in (*T_VALUES, 0):
        mode = "hard" if t else "all"
        path = OUT / name / "matched-pivots" / f"depth-{t}.json"
        if not path.is_file():
            result = choose(ctx, screen, valid, p, "ease", mode, t)
            result.update(
                ridge=ridge, operator_sha256=signature, folds=[fold_hash(screen), fold_hash(valid)]
            )
            save_json(path, result)
        r = load(path)
        assert r["operator_sha256"] == signature
        for arm in ("pure", "centered"):
            selection.append(dict(ridge=ridge, mode=mode, depth=t, arm=arm, **r["winners"][arm]))
        print(name, t, selection[-1]["pooled"], flush=True)
    write_rows(OUT / name / "matched-pivots.csv", selection)
    rules = {}
    for arm in ("pure", "centered"):
        same = [r for r in selection if r["arm"] == arm]
        for label, cs in (
            ("best", [r for r in same if r["depth"]]),
            ("all", [r for r in same if r["depth"] == 0]),
            ("128", [r for r in same if r["depth"] == 128]),
        ):
            rules["chosen_P_" + arm + "_" + label] = max(
                cs, key=lambda r: (r["pooled"], -r["depth"])
            )
    save_json(OUT / name / "matched-pivots/chosen.json", rules)


def evaluate(ctx, fold):
    rules = load(OUT / ctx.name / "matched-pivots/chosen.json")
    p, ridge = operator(ctx.name)
    events = {k: [] for k in rules}
    for n in sorted({v["depth"] for v in rules.values()}):
        method = Propagation(p, ctx.sc.freq, "hard" if n else "all", n)
        for start in range(0, len(fold.sample), 32):
            end = min(start + 32, len(fold.sample))
            y = fold.labels(start, end)
            z = method.run(fold.h[start:end])
            for tag, t in rules.items():
                if t["depth"] != n:
                    continue
                assert t["ridge"] == ridge
                final = z.first + np.float32(t["lambda"]) * z.second - np.float32(t["nu"]) * z.prior
                events[tag].append(rank(final, y, KS))
    return {k: np.concatenate(v) for k, v in events.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    select(parser.parse_args().platform)
