"""Exact EASE banks, four degree-controlled refits, and locked background coefficients."""

import argparse

import numpy as np
from population import RESULT, WORK
from split import profiles, training

# isort: split
from common import array_hash, digest, load, save_arrays, save_json
from compact import Encoder
from competitors import affine_candidates, nominees
from context import Context
from external_fit import RIDGES
from nulls import fit_bank
from ranking import Scorer
from references import classes, draw_fit, pool
from scipy import sparse
from study import read_rows, write_rows
from worlds import screen_model


def bank(r):
    path = WORK / f"empirical-{r}.npz"
    assert digest(path) == load(RESULT / f"empirical-{r}.json")["file"]
    return sparse.load_npz(path)


def fit():
    assert not (WORK / "test-y.npz").exists()
    x, _, _ = training()
    blank = np.zeros(x.shape[1], dtype=np.int32)
    for ridge in (256, 64, 128, 512, 1024, 2048):
        path = WORK / f"empirical-{ridge}.npz"
        meta = RESULT / f"empirical-{ridge}.json"
        if meta.exists():
            assert load(meta)["file"] == digest(path)
            continue
        model, record = fit_bank(x, ridge)
        assert not model.diagonal().any() and model.has_canonical_format
        sparse.save_npz(path, model)
        save_json(
            meta, dict(**record, ridge=ridge, file=digest(path), input=digest(WORK / "train.npz"))
        )
        print("fit", ridge, record, flush=True)
        del model
    records = []
    for i in range(4):
        records.append(draw_fit(x, blank, WORK / "degree", 430, i, 128, "margins"))
        print("degree", i, flush=True)
    write_rows(RESULT / "degree.csv", records)
    levels = classes(x.getnnz(axis=0), blank)[1]
    d = pool(WORK / "degree", range(4), 128, levels)
    save_arrays(WORK / "reference.npz", degree=d)
    sc = Scorer(x, bank(256))
    f = profiles("screen")
    fitted, rules = screen_model(sc, f, d, sc.scale(d))
    fitted.update(reference=digest(WORK / "reference.npz"), degree=array_hash(d))
    write_rows(
        RESULT / "background-grid.csv",
        [{"a": k[0], "c": k[1], "b": k[2], "screen": v} for k, v in rules.items()],
    )
    save_json(RESULT / "background.json", fitted)
    print(fitted["selection"]["primary"], flush=True)


def context():
    x, _, region = training()
    sc = Scorer(x, bank(256))
    rec = load(RESULT / "background.json")
    path = WORK / "reference.npz"
    assert rec["reference"] == digest(path)
    with np.load(path) as f:
        d = f["degree"]
    a, c, _ = rec["selection"]["primary"]["degree"]
    np.testing.assert_allclose(rec["scale"], sc.scale(d), rtol=1e-10)
    enc = Encoder("transfer", x, sc, region)
    return Context("transfer", enc, d, rec["scale"], (a, c * rec["scale"]))


def calibrate():
    assert not (WORK / "test-y.npz").exists()
    x = training()[0]
    screen, valid = profiles("screen"), profiles("validation")
    final = []
    for r in RIDGES:
        path = RESULT / "pruned" / f"{r}.csv"
        if not path.is_file():
            sc = Scorer(x, bank(r))
            write_rows(path, affine_candidates(sc, screen, valid))
            del sc
        final.extend(
            dict({k: float(v) for k, v in row.items()}, ridge=r)
            for row in read_rows(path)
            if row["pooled"] != ""
        )
        print("affine", r, flush=True)
    rules = {}
    for tag, b in (("signed", -1.0), ("positive", 0.0), ("absolute", 1.0), ("tuned", None)):
        pool = [p for p in final if b is None or (p["a"] == 0 and p["b"] == b)]
        rules[tag] = nominees(pool, "pooled", 1)[0]
    save_json(RESULT / "ease.json", rules)
    print(rules, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", nargs="+", choices=("fit", "calibrate"))
    for phase in p.parse_args().phase:
        (fit if phase == "fit" else calibrate)()
