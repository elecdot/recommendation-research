"""Post-review test of observable opposite-type item response slopes on KuaiRec."""

import argparse
from pathlib import Path

import dense_panel as study
import numpy as np
from scipy.special import expit

from dense_data import (
    CALIBRATION, DEVELOPMENT, DURATION_CUTS, HALVES, REFERENCE, SEED, TEST,
    initial_predictions, make_tasks, reference_means,
)


CASES = ("same_topic", "different_topic", "opposite_planted")
POLICIES = ("expected", "base", "pooled", "typed", "rank_pooled", "rank_typed")


def rotate(panel):
    order = np.r_[0:260, 560:860, 1111:1411, 860:1020, 1020:1111, 551:560, 260:551]
    assert np.unique(order).size == len(order) == 1411
    return {k: v[order] if k in ("users", "date", "long", "repeat") else v for k, v in panel.items()}


def different_topics(panel, rate):
    tags = panel["first_tag"]
    anchors, candidates = panel["items"][512:1280], panel["items"][1280:]
    bins = np.digitize(panel["duration"], DURATION_CUTS)
    rng = np.random.default_rng(SEED + 21)
    tasks = []
    for group in np.unique(bins[candidates]):
        remaining = sorted(candidates[bins[candidates] == group], key=lambda i: (rate[i], i))
        while remaining:
            b = remaining.pop(0)
            k = next((j for j, i in enumerate(remaining) if tags[b] != tags[i]), None)
            if k is None:
                break
            c = remaining.pop(k)
            if rng.integers(2):
                b, c = c, b
            left, right = anchors[tags[anchors] == tags[b]], anchors[tags[anchors] == tags[c]]
            count = min(4, len(left), len(right))
            for a in np.r_[rng.choice(left, count, replace=False), rng.choice(right, count, replace=False)]:
                tasks.append((a, b, c))
    tasks = np.array(tasks)
    keep = np.ones(len(tasks), bool)
    for h in HALVES:
        obs = panel["long"][h] >= 0
        keep &= (obs[:, tasks[:, 0]] & obs[:, tasks[:, 1]] & obs[:, tasks[:, 2]]).sum(axis=0) >= 256
    return tasks[keep]


def make_common(panel, tasks, prediction, propensity, strata, unit, rate):
    pool = np.arange(HALVES[0].start, HALVES[-1].stop)
    pairs, pair_id = np.unique(tasks[:, 1:], axis=0, return_inverse=True)
    assert np.unique(pairs).size == pairs.size
    gap = prediction[:, pairs[:, 0]] - prediction[:, pairs[:, 1]]
    median = np.median(gap[pool], axis=0)
    types = (gap > median).astype(np.uint8)
    return dict(tasks=tasks, prediction=prediction, propensity=propensity, strata=strata,
                context=study.item_context(panel, tasks, unit), rate=rate, pair_id=pair_id, types=types,
                median=median, gap=gap, pair_rate_gap=np.abs(rate[pairs[:, 0]] - rate[pairs[:, 1]]))


def balanced_labels(y, common, population, cube):
    users = np.arange(population.start, population.stop)
    tasks, strata = common["tasks"], common["strata"]
    direction = np.random.default_rng(SEED + 22).integers(0, 2, size=len(tasks))
    for i, (a, b, c) in enumerate(tasks):
        rng = np.random.default_rng([SEED + 23, population.start, i])
        complete = (y[users[:, None], [a, b, c]] >= 0).all(axis=1)
        perm = rng.permutation(users[complete])
        g = common["types"][perm, common["pair_id"][i]]
        layer = 27 * g + 9 * strata[perm, a] + 3 * strata[perm, b] + strata[perm, c]
        order = np.argsort(layer, kind="stable")
        people, layer = perm[order], layer[order]
        counts = np.bincount(layer, minlength=54)
        start = np.cumsum(counts) - counts
        rank = np.arange(len(layer)) - start[layer]
        first = np.flatnonzero((rank % 2 == 0) & (rank + 1 < counts[layer]))
        pairs = np.stack((people[first], people[first + 1]), axis=1)
        by_type = [pairs[layer[first] // 27 == t] for t in range(2)]
        m = min(len(group) for group in by_type)
        correct = np.arange(m) < round(0.60 * m)
        for t, group in enumerate(by_type):
            group = rng.permutation(group)[:m]
            # Both groups receive precisely the same mixture, with opposite signs.
            follows = rng.permutation(correct) ^ bool(direction[i] ^ t)
            for a_value in (0, 1):
                u = group[:, a_value]
                b_value = np.where(follows, a_value, 1 - a_value)
                cube[u, i, 0] = a_value
                cube[u, i, 1] = b_value
                cube[u, i, 2] = 1 - b_value


def observed_cube(y, common, case, populations):
    tasks = common["tasks"]
    cube = np.full((len(y), len(tasks), 3), -1, np.int8)
    for h in populations:
        if case == "opposite_planted":
            balanced_labels(y, common, h, cube)
        else:
            cube[h] = y[h][:, tasks]
    return cube


def pair_tables(cube, common):
    tasks = common["tasks"]
    shape = (len(tasks), 2, 2, 9)  # task, viewer type, candidate side, risk layer
    ng, ag, bg = [np.zeros(shape, np.float32) for _ in range(3)]
    eg, vg = [np.zeros(shape[:3], np.float64) for _ in range(2)]
    excess = np.zeros((*shape[:3], 2), np.float64)
    v_half = np.zeros_like(excess)
    strat = common["strata"]
    for h, half in enumerate(HALVES):
        group = np.arange(half.start, half.stop)
        for i, (a, b, c) in enumerate(tasks):
            complete = (cube[group, i] >= 0).all(axis=1)
            u = group[complete]
            labels = cube[u, i]
            kind = common["types"][u, common["pair_id"][i]]
            for k, candidate in enumerate((b, c)):
                layer = 9 * kind + 3 * strat[u, a] + strat[u, candidate]
                ya, yb = labels[:, 0], labels[:, k + 1]
                n = np.bincount(layer, minlength=18).reshape(2, 9)
                ac = np.bincount(layer, weights=ya, minlength=18).reshape(2, 9)
                bc = np.bincount(layer, weights=yb, minlength=18).reshape(2, 9)
                j = np.bincount(kind, weights=ya * yb, minlength=2)
                expected = (ac * bc / np.maximum(1, n)).sum(axis=1)
                ng[i, :, k] += n
                ag[i, :, k] += ac
                bg[i, :, k] += bc
                eg[i, :, k] += expected
                v_half[i, :, k, h] = (ac * (1 - ac / np.maximum(1, n))).sum(axis=1)
                vg[i, :, k] += v_half[i, :, k, h]
                excess[i, :, k, h] = j - expected
    num = excess.sum(axis=3)
    pooled = num.sum(axis=1) / (8 + vg.sum(axis=1))
    typed = (num + 8 * pooled[:, None, :]) / (8 + vg)
    assert np.array_equal(ng[:, :, 0].sum(axis=-1), ng[:, :, 1].sum(axis=-1))
    return dict(n=ng.sum(axis=1), a=ag.sum(axis=1), b=bg.sum(axis=1), expected=eg.sum(axis=1),
                ng=ng, ag=ag, bg=bg, eg=eg, vg=vg, excess=excess, v_half=v_half, pooled=pooled, typed=typed)


def features(common, model, users, idx):
    pre, response, pa = study.feature_blocks(common, model, users, idx)
    tasks = common["tasks"][idx]
    pair = common["pair_id"][idx]
    g = common["types"][users[:, None], pair][:, :, None]
    side_sign = np.array([1, -1], np.float32)
    aligned = (2 * g.astype(np.float32) - 1) * side_sign
    gap = common["gap"][users[:, None], pair][:, :, None] * side_sign
    layer = 3 * common["strata"][users[:, None], tasks[:, 0]][:, :, None] + common["strata"][users[:, None, None], tasks[:, 1:]]
    i = np.arange(len(idx))[None, :, None]
    side = np.arange(2)
    n, a, b = [model[key][idx] for key in ("ng", "ag", "bg")]
    totals, total_a, total_b = (x.sum(axis=3) for x in (n, a, b))
    ma, mb = (total_a + 0.5) / (totals + 1), (total_b + 0.5) / (totals + 1)
    marginal = (model["eg"][idx] - total_a * total_b / np.maximum(totals, 1)) / (
        8 + total_a * (1 - total_a / np.maximum(totals, 1)))
    extra = [np.ones_like(aligned), g, aligned, gap, side_sign]
    slopes = []
    for group in (g, 1 - g):
        count = n[i, group, side, layer]
        mm_a, mm_b = ma[i, group, side], mb[i, group, side]
        local_a = (a[i, group, side, layer] + 8 * mm_a) / (count + 8)
        local_b = (b[i, group, side, layer] + 8 * mm_b) / (count + 8)
        extra.extend([totals[i, group, side] / 600, mm_a, mm_b, local_a, local_b])
        slopes.append(marginal[i, group, side])
    # Same type-by-side and A-by-type terms for all policies, with both types'
    # exposure and one-sided counts. Only the later update reads actual pairing.
    array = np.stack(np.broadcast_arrays(*extra), axis=-1).astype(np.float32)
    slope_array = np.stack(np.broadcast_arrays(*slopes), axis=-1).astype(np.float32)
    return np.concatenate((pre, array[:, :, :, 1:]), axis=-1), np.concatenate((response, array[:, :, :, 1:], slope_array), axis=-1), pa, g


def calibrate(cube, common, model, planted):
    users = np.arange(CALIBRATION.start, CALIBRATION.stop)
    idx = np.random.default_rng(SEED + 5).choice(len(common["tasks"]), size=512, replace=False)
    x, target = [], []
    for batch in np.array_split(idx, 8):
        labels = cube[users[:, None], batch]
        visible = (labels >= 0).all(axis=2)
        pre, response, pa, _ = features(common, model, users, batch)
        if planted:
            pa = 0.5
        z = (labels[:, :, 0, None] - pa)[:, :, :, None]
        design = np.concatenate([pre, response * z], axis=-1)
        x.append(design[visible].reshape(-1, design.shape[-1]))
        target.append(labels[:, :, 1:][visible].ravel())
    return study.fit_calibration(np.concatenate(x), np.concatenate(target), max_iterations=1000)


def batches(cube, common, model, population, planted):
    users = np.arange(population.start, population.stop)
    for batch in study.batched_tasks(common["tasks"]):
        labels = cube[users[:, None], batch]
        pre, response, pa, g = features(common, model, users, batch)
        pa = np.full_like(pa, 0.5, dtype=np.float64) if planted else pa.astype(np.float64)
        cut = pre.shape[-1]
        fixed = (pre @ model["coef"][:cut]).astype(np.float64)
        adjust = (response @ model["coef"][cut:]).astype(np.float64)
        p0, p1 = expit(fixed - pa * adjust), expit(fixed + (1 - pa) * adjust)
        typed = model["typed"][batch][np.arange(len(batch))[None, :, None], g, np.arange(2)]
        yield batch, labels, pa, (p0, p1), (model["pooled"][batch], typed)


def scores(states, pa, slope, amplitude):
    change = amplitude * slope
    return np.clip(states[0] - pa * change, 0.005, 0.995), np.clip(states[1] + (1 - pa) * change, 0.005, 0.995)


def tune(cube, common, model, planted):
    grid = np.array(study.RANK_AMPLITUDES)
    sub = np.isin(grid, study.AMPLITUDES)
    n = np.zeros(DEVELOPMENT.stop - DEVELOPMENT.start)
    values = np.zeros((2, len(grid), len(n)))
    losses = np.zeros_like(values)
    for _, labels, pa, states, slopes in batches(cube, common, model, DEVELOPMENT, planted):
        visible = (labels >= 0).all(axis=2)
        n += visible.sum(axis=1)
        for k, slope in enumerate(slopes):
            for j, scale in enumerate(grid):
                p0, p1 = scores(states, pa, slope, scale)
                p = np.where(labels[:, :, 0, None] == 1, p1, p0)
                choice = np.where(p[:, :, 1] > p[:, :, 0], labels[:, :, 2], labels[:, :, 1])
                values[k, j] += (choice * visible).sum(axis=1)
                losses[k, j] += (((p - labels[:, :, 1:])**2).mean(axis=2) * visible).sum(axis=1)
    values, losses = (values / n).mean(axis=2), (losses / n).mean(axis=2)
    idx = np.r_[np.flatnonzero(sub)[losses[:, sub].argmin(axis=1)], values.argmax(axis=1)]
    return grid[idx], values[[0, 1, 0, 1], idx] - values[0, 0]


def develop(panel, work, out):
    y = panel["long"]
    p, propensity, strata, unit = initial_predictions(y, panel)
    rate = reference_means(y[REFERENCE]).astype(np.float32)
    same = make_tasks(panel)
    rows = []
    for case in CASES:
        planted = case == "opposite_planted"
        tasks = different_topics(panel, rate) if case == "different_topic" else same
        common = make_common(panel, tasks, p, propensity, strata, unit, rate)
        cube = observed_cube(y, common, case, (*HALVES, CALIBRATION, DEVELOPMENT))
        assert (cube[TEST] == -1).all()
        model = pair_tables(cube, common)
        if planted:
            assert np.all(2 * model["ag"] == model["ng"]) and np.all(2 * model["bg"] == model["ng"])
            assert np.all(model["pooled"] == 0)
            assert np.all(model["typed"][:, 0] * model["typed"][:, 1] < 0)
        model["coef"] = calibrate(cube, common, model, planted)
        amps, gains = tune(cube, common, model, planted)
        model["amplitudes"] = amps
        np.savez(work / f"types-common-{case}.npz", **common)
        np.savez(work / f"types-model-{case}.npz", **model)
        for method, scale, gain in zip(POLICIES[2:], amps, gains):
            rows.append(dict(case=case, policy=method, amplitude=scale, dev_gain=gain))
        print(case, "tasks", len(tasks), "amplitudes", amps, "development gains", gains, flush=True)
    study.csv_table(out / "dense-types-development.csv", rows)


def evaluate(panel, work, out):
    y = panel["long"]
    rows, comparisons, design, by_type = [], [], [], []
    for case in CASES:
        planted = case == "opposite_planted"
        common = study.packs(work / f"types-common-{case}.npz")
        model = study.packs(work / f"types-model-{case}.npz")
        tasks, blocks = common["tasks"], common["pair_id"]
        cube = observed_cube(y, common, case, (TEST,))
        shape = (TEST.stop - TEST.start, int(blocks.max()) + 1)
        count = np.zeros(shape, np.int16)
        values = {p: np.zeros_like(count) for p in POLICIES}
        type_counts = np.zeros((2, *shape), np.int16)
        type_values = {p: np.zeros_like(type_counts) for p in ("base", "pooled", "typed")}
        metrics = {p: np.zeros((shape[0], 5)) for p in POLICIES}
        for idx, labels, pa, states, slopes in batches(cube, common, model, TEST, planted):
            valid = (labels >= 0).all(axis=2)
            group = blocks[idx]
            np.add.at(count.T, group, valid.T)
            kinds = common["types"][TEST][:, group]
            type_masks = [valid & (kinds == code) for code in range(2)]
            for code, mask in enumerate(type_masks):
                np.add.at(type_counts[code].T, group, mask.T)
            b0, b1 = scores(states, pa, 0, 0)
            hidden = (1 - pa) * b0 + pa * b1
            by_policy = {"expected": (hidden, hidden), "base": (b0, b1)}
            for k, policy in enumerate(POLICIES[2:]):
                by_policy[policy] = scores(states, pa, slopes[k % 2], model["amplitudes"][k])
            base = np.where(labels[:, :, 0, None] == 1, b1, b0)
            base_choice = base[:, :, 1] > base[:, :, 0]
            s0, s1 = by_policy["pooled"]
            pool_p = np.where(labels[:, :, 0, None] == 1, s1, s0)
            pool_choice = pool_p[:, :, 1] > pool_p[:, :, 0]
            for policy, (p0, p1) in by_policy.items():
                p = np.where(labels[:, :, 0, None] == 1, p1, p0)
                chosen = p[:, :, 1] > p[:, :, 0]
                val = np.where(chosen, labels[:, :, 2], labels[:, :, 1])
                np.add.at(values[policy].T, group, (val * valid).T)
                if policy in type_values:
                    for code, mask in enumerate(type_masks):
                        np.add.at(type_values[policy][code].T, group, (val * mask).T)
                loss = -(labels[:, :, 1:] * np.log(p) + (1 - labels[:, :, 1:]) * np.log1p(-p)).mean(axis=2)
                metrics[policy] += np.stack(((valid & (chosen != base_choice)).sum(axis=1),
                    (valid & ((p1[:, :, 1] > p1[:, :, 0]) != (p0[:, :, 1] > p0[:, :, 0]))).sum(axis=1),
                    (valid * ((p - labels[:, :, 1:])**2).mean(axis=2)).sum(axis=1), (valid * loss).sum(axis=1),
                    (valid & (chosen != pool_choice)).sum(axis=1)), axis=1)
        counts = count.sum(axis=1)
        assert np.array_equal(type_counts.sum(axis=0), count)
        for policy, matrix in values.items():
            switch, reversal, brier, loss, vs_pool = (metrics[policy] / counts[:, None]).mean(axis=0)
            rows.append(dict(case=case, policy=policy, selected_positive=(matrix.sum(axis=1) / counts).mean(),
                             opportunity_selected=matrix.sum() / counts.sum(), switch_from_base=switch,
                             switch_from_pooled=vs_pool, switch_if_anchor_flipped=reversal, brier=brier, logloss=loss))
        for m, b in (("base", "expected"), ("pooled", "base"), ("typed", "base"), ("typed", "pooled"),
                     ("rank_pooled", "base"), ("rank_typed", "base"), ("rank_typed", "rank_pooled")):
            result = study.crossed_interval(values[m] - values[b], count)
            comparisons.append(dict(case=case, comparison=f"{m}_minus_{b}", **result))
            if m in type_values and b in type_values:
                for code in range(2):
                    result_by_type = study.crossed_interval(type_values[m][code] - type_values[b][code], type_counts[code])
                    by_type.append(dict(case=case, viewer_type=code, comparison=f"{m}_minus_{b}",
                                        choices=int(type_counts[code].sum()), **result_by_type))
        donor_counts = model["ng"].sum(axis=3)[:, :, 0]
        half_estimates = model["excess"] / (8 + model["v_half"])
        contrasts = half_estimates[:, 1] - half_estimates[:, 0]
        same_sign = contrasts[:, :, 0] * contrasts[:, :, 1] > 1e-10
        pairs = np.unique(tasks[:, 1:], axis=0)
        shared_tags = (panel["tags"][pairs[:, 0]] * panel["tags"][pairs[:, 1]]).sum(axis=1)
        design.append(dict(case=case, viewers=shape[0], candidate_pairs=shape[1], triplets=len(tasks),
            choices=int(count.sum()), mean_donors=donor_counts.sum(axis=1).mean(),
            candidate_pairs_without_shared_tag=int((shared_tags == 0).sum()),
            donor_high_fraction=(donor_counts[:, 1] / donor_counts.sum(axis=1)).mean(),
            test_high_fraction=type_counts[1].sum() / count.sum(), median_reference_appeal_gap=np.median(common["pair_rate_gap"]),
            source_opposite_typed_slopes=(model["typed"][:, 0] * model["typed"][:, 1] < 0).mean(),
            source_reproduced_type_slope_order=same_sign.mean(), max_abs_pooled_slope=np.abs(model["pooled"]).max()))
    study.csv_table(out / "dense-types-ranking.csv", rows)
    study.csv_table(out / "dense-types-contrasts.csv", comparisons)
    study.csv_table(out / "dense-types-design.csv", design)
    study.csv_table(out / "dense-types-by-group.csv", by_type)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("develop", "evaluate"))
    parser.add_argument("--work", type=Path, default=study.WORK)
    parser.add_argument("--results", type=Path, default=study.HERE / "results")
    args = parser.parse_args()
    args.results.mkdir(parents=True, exist_ok=True)
    panel = rotate(study.packs(args.work / "panel.npz"))
    (develop if args.stage == "develop" else evaluate)(panel, args.work, args.results)


if __name__ == "__main__":
    main()
