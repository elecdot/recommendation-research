"""Distinguish pivot reach, mass, known inputs and the single common correction vector."""

from collections import defaultdict

import numpy as np
from common import KS, OUT
from exposure import Projector
from metrics import rank
from operating import propagation_rules
from pivot_controls import choice
from pivots import Propagation, get_operator
from two_sides import KEYS, LABELS, read_state, score
from user_graph import evaluate


def paired_blocks(ctx, fold):
    from context import features
    from operating import selected

    z = selected(ctx.name, "full")
    done = defaultdict(list)
    for key in KEYS:
        state, r = read_state(ctx, key)
        for h, y, _, _, d, _, base in features(ctx, fold):
            values = score(state, ctx.sc.positive, h)
            for label, v in zip(LABELS, values):
                b = r["choices"][label]["winner"]["b"]
                path = f"block_{key}_{label}"
                actual = rank(base + np.float32(b) * (v - d), y)
                done[path].append(actual)
                fixed = actual if z == b else rank(base + np.float32(z) * (v - d), y)
                done[path + "_common"].append(fixed)
        del state
    return {k: np.concatenate(rows) for k, rows in done.items()}


def users(ctx, fold):
    from common import load

    registry = load(OUT / ctx.name / "user-graphs.json")
    settings = [(k, r["cap"]) for k, r in registry.items() if k != "svd"]
    raw = evaluate(ctx.encoder.x, fold, settings, ks=KS)
    return {"user_" + tag: raw[:, j] for j, (tag, _) in enumerate(settings)}


def additions(ctx, fold):
    """Compare fixed switches. The second set of EASE controls also gets its own calibration."""
    settings = propagation_rules(ctx.name)
    project = Projector(ctx.market, ctx.sc.freq)
    scores = defaultdict(list)
    projections = defaultdict(list)
    detail = defaultdict(list)
    for k, label in (("ease", "ease_centered_128"), ("walk", "walk_centered_best")):
        op = get_operator(ctx, k)
        winner = settings[label]
        cap = winner["count"]
        lam = np.float32(winner["lambda"])
        nu = np.float32(winner["nu"])
        freq = ctx.sc.freq
        pi = (freq / freq.sum()).astype(np.float32)
        uniform = np.asarray(
            op.sum(axis=0, dtype=float) / np.count_nonzero(freq), np.float32
        ).ravel()
        mass_scale = float((op.T @ (freq / freq.sum())).sum())
        modes = (
            "hard",
            "all",
            "mass_all",
            "random",
            "soft",
            "drop",
            "refill",
            "seen",
            "uniform",
            "square",
            "unit",
            "landmark",
        )
        tests = {m: Propagation(op, freq, m, 0 if m == "all" else cap) for m in modes}
        tuned = (
            {m: choice(ctx.name, "ease", m, 0 if m == "all" else cap) for m in modes}
            if k == "ease"
            else {}
        )
        for start in range(0, len(fold.sample), 32):
            end = min(len(fold.sample), start + 32)
            h = fold.h[start:end]
            y = fold.labels(start, end)
            for mode, method in tests.items():
                z = method.run(h, start)
                tag = f"{k}_{mode}"
                actual = z.first + lam * z.second - nu * z.prior
                scores[tag + "_held"].append(rank(actual, y))
                detail[tag].append(
                    np.stack([z.visits, z.known, z.mass, z.first_mass, z.work], axis=1)
                )
                if mode in tuned:
                    row = tuned[mode]
                    tuned_score = (
                        z.first
                        + np.float32(row["lambda"]) * z.second
                        - np.float32(row["nu"]) * z.prior
                    )
                    scores[tag + "_retuned"].append(rank(tuned_score, y))
                if mode != "hard":
                    continue
                projections[tag + "_held"].append(project.score(actual, y))
                projections[k + "_first"].append(project.score(z.first, y))
                raw = z.first + lam * z.second
                for tweak, variant in (
                    ("first", z.first),
                    ("only_positive", raw),
                    ("only_bias", z.first - nu * z.prior),
                    ("expectation", raw - lam * z.prior),
                    ("no_first", lam * z.second - nu * z.prior),
                    ("frequency", raw - nu * z.mass[:, None] * np.float32(mass_scale) * pi),
                    ("uniform_prior", raw - nu * z.mass[:, None] * uniform),
                    ("all_mass", raw - nu * z.first_mass[:, None] * method.expected),
                ):
                    scores[k + "_" + tweak].append(rank(variant, y))
    return (
        {key: np.concatenate(v) for key, v in scores.items()},
        {key: np.concatenate(v) for key, v in projections.items()},
        {key: np.concatenate(v) for key, v in detail.items()},
    )


def contribution(fold, ids, eligibility):
    """Decompose observed DCG by actual training co-occurrence, holding the rank positions."""
    k = 100
    rank_ids = ids[:, :k]
    users = np.repeat(np.arange(len(rank_ids), dtype=np.int32), k)
    items = rank_ids.ravel().astype(np.int32)
    hits = np.asarray(fold.y[users, items]).reshape(rank_ids.shape)
    direct = np.asarray(eligibility[users, items]).reshape(rank_ids.shape) > 0
    weight = 1.0 / np.log2(2.0 + np.arange(k))
    norm = weight.cumsum()[np.minimum(k, fold.y.getnnz(axis=1)) - 1]
    mass = hits * weight[None, :] / norm[:, None]
    return np.stack([(mass * direct).sum(1), (mass * ~direct).sum(1), direct.sum(1)], axis=1)


def compare_lists(ids, rival):
    assert ids.shape == rival.shape
    a, b = ids[:, :100], rival[:, :100]
    positions = (a != b).sum(axis=1)
    members = np.empty(len(a), int)
    # Count set differences without expanding one dense vector per user.
    for start in range(0, len(a), 1000):
        end = min(start + 1000, len(a))
        offset = np.arange(end - start, dtype=np.int32)[:, None] * 65536
        x = a[start:end] + offset
        y = b[start:end] + offset
        members[start:end] = np.isin(x, y, assume_unique=True, kind="sort", invert=True).sum(1)
    return np.stack([positions, members], axis=1)
