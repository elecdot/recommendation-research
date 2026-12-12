"""Development screen for applying a grouped coefficient only at nonzero direct links."""

import argparse

import numpy as np
from common import OUT
from context import TASKS, context, development
from metrics import sweep
from pivots import get_operator
from study import write_rows
from tables import source_mean, subtract_at_support

GRID = (
    -4.0,
    -2.0,
    -1.0,
    -0.75,
    -0.5,
    -0.375,
    -0.25,
    -0.1875,
    -0.125,
    -0.0625,
    -0.03125,
    -0.015625,
    -0.0078125,
    0.0,
    0.0078125,
    0.015625,
    0.03125,
    0.0625,
    0.125,
    0.1875,
    0.25,
    0.375,
    0.5,
    0.75,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    6.0,
    8.0,
    16.0,
    32.0,
    128.0,
)


def term(ctx, w, key, g):
    sc = ctx.sc
    codes = ctx.encoder.codes(g)
    if key == "Qzero":
        mean = source_mean(sc.negative, codes, sc.freq, sc.positive)
    elif key == "Q":
        mean = source_mean(sc.negative, codes, sc.freq)
    elif key == "positive":
        mean = source_mean(sc.positive, codes, sc.freq)
    elif key == "density":
        mean = source_mean(w.sign(), codes, sc.freq)
    elif key == "direct":
        mean = source_mean(w, codes, sc.freq)
    else:
        raise ValueError(key)
    signal = subtract_at_support(mean, w)
    t = float(np.sum(w.T @ sc.freq, dtype=float) / np.sum(signal.T @ sc.freq, dtype=float))
    signal.data *= np.float32(t)
    return signal, t


def evaluate(w, z, f, slopes):
    values = []
    for a in range(0, len(f.sample), 32):
        b = min(a + 32, len(f.sample))
        h = f.h[a:b]
        values.append(
            sweep((h @ w).toarray(order="C"), (h @ z).toarray(order="C"), slopes, f.labels(a, b))[
                :, :, 0
            ]
        )
    return np.concatenate(values).mean(0)


def grid(ctx, w, operator, group, key, screen, valid):
    signal, scale = term(ctx, w, key, group)
    a = evaluate(w, signal, screen, GRID)
    pool = sorted(range(len(GRID)), key=lambda i: (-a[i], abs(GRID[i])))
    candidates = {0.0, *(GRID[i] for i in pool[:3])}
    for sign in (1, -1):
        candidates.add(next(GRID[i] for i in pool if GRID[i] * sign > 0))
    bs = sorted(candidates)
    v = dict(zip(bs, evaluate(w, signal, valid, bs)))
    n, m = len(screen.sample), len(valid.sample)
    rows = []
    for b, t in zip(GRID, a):
        other = v.get(b)
        avg = "" if other is None else (t * n + other * m) / (n + m)
        rows.append(
            {
                "operator": operator,
                "group": group,
                "stat": key,
                "slope": b,
                "scale": scale,
                "screen": t,
                "validation": other if other is not None else "",
                "pooled": avg,
            }
        )
    return rows


def run(name):
    ctx = context(name)
    screen, valid = development(name, "screen"), development(name, "validation")
    rows = []
    for op in ("walk", "ease"):
        w = get_operator(ctx, op)
        for groups in ("visits-64", "octave"):
            for key in ("Qzero", "Q", "positive", "density", "direct"):
                batch = grid(ctx, w, op, groups, key, screen, valid)
                rows.extend(batch)
                best = max(
                    (r for r in batch if r["pooled"] != ""),
                    key=lambda r: (r["pooled"], -abs(r["slope"])),
                )
                base = next(r for r in batch if r["slope"] == 0.0)
                print(
                    name,
                    op,
                    groups,
                    key,
                    best["slope"],
                    round(best["pooled"] - base["pooled"], 7),
                    flush=True,
                )
    write_rows(OUT / name / "edge-calibration.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("names", nargs="+", choices=TASKS)
    for name in p.parse_args().names:
        run(name)
