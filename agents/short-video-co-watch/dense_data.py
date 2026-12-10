"""Read the pinned KuaiRec release and build the fixed offline choice problems."""

import ast
import csv
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np


SEED = 20261210
REFERENCE = slice(0, 260)
HALVES = (slice(260, 560), slice(560, 860))
CALIBRATION = slice(860, 1020)
DEVELOPMENT = slice(1020, 1120)
TEST = slice(1120, 1411)
DURATION_CUTS = [7000, 12000, 18000, 30000, 60000]
ARCHIVE_SHA = "c23f211cf109c7a060a25a4afe9e8c681b1ccbbc816cca921d87ad37dd11c70c"


def prepare(work: Path):
    archive = work / "KuaiRec.zip"
    with archive.open("rb") as raw:
        assert hashlib.file_digest(raw, "sha256").hexdigest() == ARCHIVE_SHA
    record_count = 4_676_570
    rows = np.empty((record_count, 5), np.int32)
    with zipfile.ZipFile(archive) as release:
        def reader(name):
            return io.TextIOWrapper(release.open(f"KuaiRec 2.0/data/{name}"))

        with reader("small_matrix.csv") as data:
            records = csv.reader(data)
            assert next(records)[:6] == [
                "user_id", "video_id", "play_duration", "video_duration", "time", "date"
            ]
            for i, row in enumerate(records):
                rows[i] = int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(float(row[5] or 0))
        assert i + 1 == record_count
        user_ids, user = np.unique(rows[:, 0], return_inverse=True)
        video_ids, item = np.unique(rows[:, 1], return_inverse=True)
        shape = (len(user_ids), len(video_ids))
        assert shape == (1411, 3327)
        assert len(np.unique(user * len(video_ids) + item)) == record_count
        valid = (rows[:, 2] >= 0) & (rows[:, 3] > 0)
        long_view = np.full(shape, -1, np.int8)
        repeat = long_view.copy()
        date = np.zeros(shape, np.int32)
        index = (user[valid], item[valid])
        played, length = rows[valid, 2], rows[valid, 3]
        long_view[index] = played >= np.minimum(18000, length)
        repeat[index] = played > 2 * length
        date[index] = rows[valid, 4]
        order = np.argsort(item[valid], kind="stable")
        groups = np.split(length[order], np.flatnonzero(np.diff(item[valid][order])) + 1)
        duration = np.asarray([np.median(group) for group in groups])
        assert len(duration) == len(video_ids)
        with reader("item_categories.csv") as data:
            tags = {int(row["video_id"]): ast.literal_eval(row["feat"]) for row in csv.DictReader(data)}
        labels = [tags[i] for i in video_ids]
        # Empty lists, when present, share a separate unknown category.
        unknown = 1 + max(tag for label in labels for tag in label)
        labels = [label or [unknown] for label in labels]
        categories = np.zeros((len(labels), unknown + 1), np.float32)
        for i, label in enumerate(labels):
            categories[i, label] = 1
        with reader("item_daily_features.csv") as data:
            authors = {}
            for row in csv.DictReader(data):
                authors.setdefault(int(row["video_id"]), int(row["author_id"]))
        author = np.asarray([authors.get(i, -1) for i in video_ids])

    users = np.random.default_rng(SEED).permutation(len(user_ids))
    items = np.random.default_rng(SEED + 1).permutation(len(video_ids))
    panel = dict(
        long=long_view[users], repeat=repeat[users], date=date[users], users=user_ids[users],
        videos=video_ids, items=items, duration=duration, tags=categories, author=author,
        first_tag=np.asarray([label[0] for label in labels]),
    )
    np.savez_compressed(work / "panel.npz", **panel)
    print(f"release rows={record_count} valid={valid.sum()} known_dates={(rows[valid, 4] > 0).sum()}")


def reference_means(y):
    valid = y >= 0
    return (np.maximum(y, 0).sum(axis=0) + 0.5) / (valid.sum(axis=0) + 1)


def make_tasks(panel):
    """Pair equivalent candidate types and attach independent fixed anchors."""
    anchors, candidates = panel["items"][512:1280], panel["items"][1280:]
    rate = reference_means(panel["long"][REFERENCE])
    tag = panel["first_tag"]
    length_bin = np.digitize(panel["duration"], DURATION_CUTS)
    groups = {}
    for item in candidates:
        groups.setdefault((tag[item], length_bin[item]), []).append(item)
    rng = np.random.default_rng(SEED + 2)
    tasks = []
    for group in sorted(groups):
        ordered = sorted(groups[group], key=lambda item: (rate[item], panel["videos"][item]))
        for left, right in zip(ordered[::2], ordered[1::2]):
            if rng.integers(2):
                left, right = right, left
            matching = anchors[tag[anchors] == tag[left]]
            matched = rng.choice(matching, size=min(4, len(matching)), replace=False)
            other = rng.choice(anchors[~np.isin(anchors, matched)], size=4, replace=False)
            tasks.extend((a, left, right) for a in np.r_[matched, other])
    tasks = np.asarray(tasks)
    eligible = np.ones(len(tasks), dtype=bool)
    for half in HALVES:
        observed = panel["long"][half] >= 0
        counts = (observed[:, tasks[:, 0]] & observed[:, tasks[:, 1]] & observed[:, tasks[:, 2]]).sum(axis=0)
        eligible &= counts >= 256
    print(f"triplets eligible={eligible.sum()} out_of={len(tasks)}")
    return tasks[eligible]


def initial_predictions(y, panel, history_count=512):
    """Columnwise ridge from profile history to each target, with no A–B products."""
    items = panel["items"][:history_count]
    rate = reference_means(y[REFERENCE])
    if history_count == 0:
        reference_history = y[REFERENCE][:, panel["items"][:512]]
        propensity = np.full(len(y), reference_history[reference_history >= 0].mean(), np.float32)
        risk = np.broadcast_to(rate, y.shape).astype(np.float32)
        return np.clip(risk, 0.005, 0.995), propensity, np.zeros(y.shape, np.int8), None
    observed = y[:, items] >= 0
    residual = np.where(observed, y[:, items] - rate[items], 0)
    propensity = (np.maximum(y[:, items], 0).sum(axis=1) + 0.5) / (observed.sum(axis=1) + 1)
    centered = residual - (residual.sum(axis=1) / observed.sum(axis=1))[:, None] * observed
    content = np.column_stack((
        panel["tags"], np.eye(len(DURATION_CUTS) + 1)[np.digitize(panel["duration"], DURATION_CUTS)],
    ))[items]
    preferences = (centered @ content) / (8 + observed @ content)
    _, _, components = np.linalg.svd(centered[REFERENCE], full_matrices=False)
    design = np.column_stack((propensity, preferences, centered @ components[:16].T))
    design -= design[REFERENCE].mean(axis=0)
    scale = design[REFERENCE].std(axis=0)
    design /= np.where(scale > 1e-6, scale, 1)
    train = design[REFERENCE]
    # Missing target cells give zero deviations from that target's reference mean.
    target = np.where(y[REFERENCE] >= 0, y[REFERENCE] - rate, 0)
    coefficients = np.linalg.solve(train.T @ train + 100 * np.eye(train.shape[1]), train.T @ target)
    raw = (rate + design @ coefficients).astype(np.float32)
    donors = raw[HALVES[0].start:HALVES[1].stop]
    low, high = np.quantile(donors, [1 / 3, 2 / 3], axis=0)
    strata = ((raw > low).astype(np.int8) + (raw > high)).astype(np.int8)
    centered_donors = donors - donors.mean(axis=0)
    unit = centered_donors / np.sqrt((centered_donors**2).sum(axis=0)).clip(1e-6)
    return np.clip(raw, 0.005, 0.995), propensity.astype(np.float32), strata, unit


def observations(y, users, tasks, task_ids, injected=False):
    """Missing cell = -1. Artificial outcomes are fixed for each user/triplet/side."""
    data = y[users[:, None, None], tasks[None, :, :]].copy()
    if injected:
        orientation = np.random.default_rng(SEED + 3).integers(0, 2, size=1 + int(task_ids.max()))[task_ids]
        # Counter-based uniform gives identical outcomes independently of batch boundaries.
        for k in (1, 2):
            key = ((users[:, None].astype(np.uint64) + 1) * 65537 + task_ids.astype(np.uint64)) * 3 + k
            key += np.uint64(0x9E3779B97F4A7C15)
            key = (key ^ (key >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
            key = (key ^ (key >> 27)) * np.uint64(0x94D049BB133111EB)
            key ^= key >> 31
            replace = (key < np.uint64(0.3 * 2**64)) & (data[:, :, k] >= 0) & (data[:, :, 0] >= 0)
            synthetic = np.where(orientation == k - 1, data[:, :, 0], 1 - data[:, :, 0])
            np.copyto(data[:, :, k], synthetic, where=replace)
    return data


def conditions(family):
    if family == "injected":
        return [("uniform", 64)]
    budgets = [16, 64, 256] if family == "long" else [64]
    return [("full", 0)] + [(kind, n) for n in budgets for kind in ("uniform", "targeted")]


def donor_statistics(y, prediction, propensity, strata, tasks, family, settings=None):
    """For each joint audience keep stratum margins and the separately accessible pairing slope."""
    t = len(tasks)
    output = {}
    selected = conditions(family) if settings is None else settings
    for kind, budget in selected:
        output[kind, budget] = {
            key: np.zeros(shape, np.float32) for key, shape in {
                "n": (t, 2, 9), "a": (t, 2, 9), "b": (t, 2, 9),
                "expected": (t, 2), "denominator": (t, 2),
                "excess": (t, 2, 2), "affinity": (t,),
            }.items()
        }
    rng = np.random.default_rng(SEED + 4)
    for h, half in enumerate(HALVES):
        users = np.arange(half.start, half.stop)
        keys = rng.exponential(size=(t, len(users)))
        for start in range(0, t, 128):
            idx = np.arange(start, min(t, start + 128))
            batch = tasks[idx]
            values = observations(y, users, batch, idx, family == "injected").transpose(1, 0, 2)
            for i, (a, b, c) in enumerate(batch):
                j = idx[i]
                visible = np.flatnonzero((values[i] >= 0).all(axis=1))
                common = users[visible]
                interest = prediction[common[:, None], [a, b, c]].mean(axis=1) - propensity[common]
                # Exact top-third membership, with donor order breaking profile ties.
                favored = np.zeros(len(visible), dtype=bool)
                favored[np.argsort(-interest, kind="stable")[:(len(visible) + 2) // 3]] = True
                priority = keys[j, visible]
                order = {"uniform": np.argsort(priority), "targeted": np.argsort(priority / (1 + 8 * favored))}
                layers = 3 * strata[common, a, None] + strata[common[:, None], [b, c]]
                for (kind, budget), stats in output.items():
                    keep = np.arange(len(common)) if kind == "full" else order[kind][:budget]
                    response = values[i, visible[keep]]
                    stats["affinity"][j] += favored[keep].mean() / 2
                    for side in range(2):
                        s = layers[keep, side]
                        ya, yb = response[:, 0], response[:, side + 1]
                        count = np.bincount(s, minlength=9)
                        a_count = np.bincount(s, weights=ya, minlength=9)
                        b_count = np.bincount(s, weights=yb, minlength=9)
                        exp = np.sum(a_count * b_count / np.maximum(1, count))
                        denom = np.sum(a_count * (1 - a_count / np.maximum(1, count)))
                        stats["n"][j, side] += count
                        stats["a"][j, side] += a_count
                        stats["b"][j, side] += b_count
                        stats["expected"][j, side] += exp
                        stats["denominator"][j, side] += denom
                        stats["excess"][j, side, h] = np.sum(ya * yb) - exp
    for (kind, budget), stats in output.items():
        n = stats["n"].sum(axis=2)
        assert np.all(n[:, 0] == n[:, 1])
        assert not budget or np.all(n == 2 * budget)
        assert np.all(stats["a"] <= stats["n"]) and np.all(stats["b"] <= stats["n"])
    return output
