"""Post-hoc controls: retain negative locations and flatten only their within-group amplitudes."""

import argparse
from collections import defaultdict

import numpy as np
from common import CACHE, OUT, save_arrays, save_json
from context import TASKS, context, features
from mechanism_paths import aggregate, split_game
from metrics import paired, rank
from operating import selected
from readout import read_events
from scoring import membership
from sealed import open_role, verify
from study import write_rows
from supplement import CORRECTED, G, make
from tables import GroupTable, subtract_at_support

FACTORS = ("flatten_magnitudes", "redistribute_support", "broadcast_to_positives")


def flat(sc, codes):
    ids = np.flatnonzero(codes >= 0)
    d = sc.freq[ids].astype(float)
    mem = membership(codes[ids], d)
    data = sc.negative[ids]
    num = (mem @ data).tocsr()
    den = (mem @ data.sign()).tocsr()
    counts = (membership(codes[ids], np.ones_like(d)) @ data.sign()).tocsr()
    for arr in (num, den, counts):
        arr.sort_indices()
    for arr in (den, counts):
        np.testing.assert_array_equal(arr.indptr, num.indptr)
        np.testing.assert_array_equal(arr.indices, num.indices)
    ratio = num.copy()
    ratio.data /= den.data
    encoded = GroupTable(codes, ratio.astype(np.float32))
    result = subtract_at_support(encoded, sc.negative)
    assert result.nnz == sc.negative.nnz
    check = (mem @ result[ids]).tocsr()
    check.sort_indices()
    np.testing.assert_array_equal(check.indices, num.indices)
    np.testing.assert_allclose(check.data, num.data, rtol=1e-6, atol=1e-14)
    record = {
        "nonzero_cells": int(num.nnz),
        "edges": int(data.nnz),
        "singleton_fraction": float(np.mean(counts.data == 1)),
        "mass_singles": float(num.data[counts.data == 1].sum() / num.data.sum()),
        "mass_lt8": float(num.data[counts.data < 8].sum() / num.data.sum()),
        "rel_error": float(
            np.linalg.norm((sc.negative - result).data.astype(float))
            / np.linalg.norm(sc.negative.data.astype(float))
        ),
    }
    return result, record


def run(name, role):
    assert role != "suffix"
    verify(name)
    ctx = context(name)
    f = open_role(name, role, True)
    z = selected(name, "full")
    gates = make(ctx, CORRECTED, None)
    smoothed, record = flat(ctx.sc, ctx.encoder.codes("visits-64"))
    events = defaultdict(list)
    games = []
    for h, y, _, _, d, m, base in features(ctx, f):
        s = (h @ smoothed).toarray()
        c = gates.score(h)
        g = gates.groups.score(h)
        orig = base + np.float32(z) * (m - d)
        # Use exact calibrated switches for all endpoints. Avoid different rounding in the sums.
        diff = [s - m, c - s, g - c]
        game = split_game(orig, y, z, diff, {1: s - m, 3: c - m, 7: g - m})
        for idx, (tag, value) in enumerate(
            (("M", m), ("S", s), ("C", c), ("G", g), ("M_plus", m + (g - c)))
        ):
            exact = rank(base + np.float32(z) * (value - d), y, (100,))[:, 0]
            game[(0, 1, 3, 7, 4)[idx]] = exact
            events[tag].append(exact)
        games.append(game)
    events = {k: np.concatenate(v) for k, v in events.items()}
    game = np.concatenate(games, axis=1)
    reference = read_events(name, role, ["native"])["ndcg"]
    for k, tag in (("M", "ref_full"), ("G", "common_" + G), ("C", "common_" + CORRECTED)):
        np.testing.assert_allclose(events[k], reference[tag][:, 1], rtol=0, atol=2e-13)
    folder = OUT / "assessment" / f"{name}-{role}"
    folder.mkdir(parents=True, exist_ok=True)
    save_arrays(CACHE / name / "events" / role / "paired-support.npz", game=game, **events)
    write_rows(folder / "support-paths.csv", aggregate(game, FACTORS, "support"))
    rows = [
        dict(lhs=a, rhs=b, **paired(events[a], events[b]))
        for a, b in (
            ("G", "M"),
            ("G", "C"),
            ("C", "S"),
            ("S", "M"),
            ("M_plus", "M"),
            ("M_plus", "G"),
            ("C", "M"),
        )
    ]
    save_json(folder / "support-info.json", dict(b=z, **record))
    write_rows(folder / "support.csv", rows)
    print(
        name, role, record, [(r["lhs"], r["rhs"], round(r["delta"], 7)) for r in rows], flush=True
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=TASKS)
    parser.add_argument("role")
    args = parser.parse_args()
    run(args.name, args.role)
