"""Rotate KuaiRec evaluation viewers and vary only the target's disclosed profile."""

import argparse
import csv
from pathlib import Path

# dense_panel sets the two-thread limit before importing NumPy.
import dense_panel as study
import numpy as np
from scipy.special import expit

from dense_data import (
    DEVELOPMENT, HALVES, REFERENCE, donor_statistics, initial_predictions,
    make_tasks, observations, reference_means,
)


EVALUATION = slice(1120, 1380)
CASES = (("long", 0), ("long", 16), ("long", 512), ("injected", 0))
BASES = ("blind", "expected", "broad")
UPDATES = ("always", "agree", "rank_always", "rank_agree")


def rotate(panel):
    order = np.r_[1120:1380, 260:1120, 0:260, 1380:1411]
    assert np.unique(order).size == len(order) == 1411
    return {key: val[order] if key in ("users", "date", "long", "repeat") else val
            for key, val in panel.items()}


def accessible_margins(y, tasks, rich, coarse, stats):
    """Marginalize nine rich source layers conditional on the disclosed risk layer."""
    n, a, b = [stats[key] for key in ("n", "a", "b")]
    total = n.sum(axis=2, keepdims=True)
    prior = n / total
    a_rate = (a + 8 * (a.sum(axis=2, keepdims=True) + 0.5) / (total + 1)) / (n + 8)
    b_rate = (b + 8 * (b.sum(axis=2, keepdims=True) + 0.5) / (total + 1)) / (n + 8)
    output = {key: np.zeros_like(n) for key in ("accessible_a", "accessible_b", "accessible_slope")}
    pool = np.arange(HALVES[0].start, HALVES[-1].stop)
    for i, (anchor, left, right) in enumerate(tasks):
        users = pool[(y[pool[:, None], [anchor, left, right]] >= 0).all(axis=1)]
        for side, candidate in enumerate((left, right)):
            r = 3 * rich[users, anchor] + rich[users, candidate]
            q = 3 * coarse[users, anchor] + coarse[users, candidate]
            count = np.bincount(9 * q + r, minlength=81).reshape(9, 9)
            assert np.array_equal(count.sum(axis=0), n[i, side])
            weights = (count + 4 * prior[i, side]) / (count.sum(axis=1, keepdims=True) + 4)
            pa, pb = a_rate[i, side], b_rate[i, side]
            mu_a, mu_b = weights @ pa, weights @ pb
            output["accessible_a"][i, side] = mu_a
            output["accessible_b"][i, side] = mu_b
            output["accessible_slope"][i, side] = (weights @ (pa * pb) - mu_a * mu_b) / (mu_a * (1 - mu_a))
    return output


def score_batches(y, common, model, family, population):
    users = np.arange(population.start, population.stop)
    tasks = common["tasks"]
    for idx in study.batched_tasks(tasks):
        labels = observations(y, users, tasks[idx], idx, family == "injected")
        pre, response, pa = study.feature_blocks(common, model, users, idx)
        cut = pre.shape[-1]
        pa = pa.astype(np.float64)
        fixed = (pre @ model["broad_coef"][:cut]).astype(np.float64)
        adjust = (response @ model["broad_coef"][cut:]).astype(np.float64)
        p0 = np.clip(expit(fixed - pa * adjust), 0.005, 0.995)
        p1 = np.clip(expit(fixed + (1 - pa) * adjust), 0.005, 0.995)
        blind = np.clip(expit((pre @ model["blind_coef"][:cut]).astype(np.float64)), 0.005, 0.995)
        expected = pa * p1 + (1 - pa) * p0
        states = {"blind": (blind, blind), "expected": (expected, expected), "broad": (p0, p1)}
        yield idx, labels, pa, states


def actual(states, labels):
    p0, p1 = states
    return np.where(labels[:, :, 0, None] == 1, p1, p0)


def choice_values(scores, labels):
    return np.where(scores[:, :, 1] > scores[:, :, 0], labels[:, :, 2], labels[:, :, 1])


def adjusted(states, pa, slope, amplitude):
    delta = amplitude * slope
    p0, p1 = states
    return (np.clip(p0 - pa * delta, 0.005, 0.995), np.clip(p1 + (1 - pa) * delta, 0.005, 0.995))


def select(y, common, model, family):
    n_users = DEVELOPMENT.stop - DEVELOPMENT.start
    values = np.zeros((len(BASES), n_users))
    counts = np.zeros(n_users)
    for _, labels, _, states in score_batches(y, common, model, family, DEVELOPMENT):
        visible = (labels >= 0).all(axis=2)
        counts += visible.sum(axis=1)
        for i, name in enumerate(BASES):
            values[i] += (choice_values(actual(states[name], labels), labels) * visible).sum(axis=1)
    means = (values / counts).mean(axis=1)
    best = BASES[int(np.argmax(means))]
    grid = np.array(study.RANK_AMPLITUDES)
    primary_grid = np.isin(grid, study.AMPLITUDES)
    loss = np.zeros((2, len(grid), n_users))
    value = np.zeros_like(loss)
    slopes = study.signals(model)[:2]
    for idx, labels, pa, states in score_batches(y, common, model, family, DEVELOPMENT):
        visible = (labels >= 0).all(axis=2)
        for s, slope in enumerate(slopes):
            for k, amp in enumerate(grid):
                p = actual(adjusted(states[best], pa, slope[idx], amp), labels)
                loss[s, k] += (((p - labels[:, :, 1:]) ** 2).mean(axis=2) * visible).sum(axis=1)
                value[s, k] += (choice_values(p, labels) * visible).sum(axis=1)
    mean_loss = (loss / counts).mean(axis=2)
    mean_value = (value / counts).mean(axis=2)
    amplitudes = np.r_[grid[primary_grid][mean_loss[:, primary_grid].argmin(axis=1)], grid[mean_value.argmax(axis=1)]]
    return best, amplitudes, means, mean_value.max(axis=1)


def develop(panel, work, out):
    tasks = make_tasks(panel)
    y = panel["long"]
    rich_p, rich_prop, rich, unit = initial_predictions(y, panel)
    context = study.item_context(panel, tasks, unit)
    prior = reference_means(y[REFERENCE]).astype(np.float32)
    rows = []
    for family in ("long", "injected"):
        # Donor pairings, residuals, and support are identical across target budgets.
        stats = donor_statistics(y, rich_p, rich_prop, rich, tasks, family, settings=[("full", 0)])[("full", 0)]
        for name, budget in CASES:
            if name != family:
                continue
            risk, prop, coarse = (rich_p, rich_prop, rich) if budget == 512 else initial_predictions(y, panel, budget)[:3]
            if not budget:
                assert np.all(risk == risk[0]) and np.all(prop == prop[0]) and np.all(coarse == 0)
            model = {**stats, **accessible_margins(y, tasks, rich, coarse, stats)}
            common = dict(tasks=tasks, prediction=risk, propensity=prop, strata=coarse, context=context, rate=prior)
            model["broad_coef"] = study.calibrated_model(y, common, model, family)
            model["blind_coef"] = study.calibrated_model(y, common, model, family, blind=True)
            best, amps, rates, rank_rates = select(y, common, model, family)
            np.savez(work / f"cold-common-{family}-{budget}.npz", **common)
            np.savez(work / f"cold-model-{family}-{budget}.npz", **model, best=best, amplitudes=amps)
            rows.append(dict(target=family, profile_positions=budget, best_broad=best,
                             **dict(zip((f"dev_{k}" for k in BASES), rates)),
                             **dict(zip((f"amplitude_{k}" for k in UPDATES), amps)),
                             dev_rank_always=rank_rates[0], dev_rank_agree=rank_rates[1]))
            print(f"{family} profile={budget} best={best} amplitudes={amps} development={rates}", flush=True)
    for row in rows:
        eligible = [r for r in rows if r["target"] == row["target"] and r["profile_positions"] <= row["profile_positions"]]
        for key, methods in (
            ("blind", ("blind", "expected")), ("actual", ("broad",)),
            ("best", BASES), ("pair", ("rank_always", "rank_agree")),
        ):
            choices = [(r[f"dev_{p}"], r["profile_positions"], p) for r in eligible for p in methods]
            _, budget, policy = max(choices, key=lambda candidate: candidate[0])
            row[f"fallback_{key}"] = f"{budget}/{policy}"
    study.csv_table(out / "dense-cold-development.csv", rows)


def records(y, common, model, family):
    best = str(model["best"])
    tasks = common["tasks"]
    pairs, mapping = np.unique(tasks[:, 1:], axis=0, return_inverse=True)
    assert np.unique(pairs).size == pairs.size
    n_users = EVALUATION.stop - EVALUATION.start
    n = np.zeros((n_users, len(pairs)), np.int16)
    values = {p: np.zeros_like(n) for p in (*BASES, *UPDATES)}
    metrics = {p: np.zeros((n_users, 6)) for p in values}
    slopes = study.signals(model)[:2]
    for idx, labels, pa, states in score_batches(y, common, model, family, EVALUATION):
        visible = (labels >= 0).all(axis=2)
        group = mapping[idx]
        np.add.at(n.T, group, visible.T)
        for k, policy in enumerate(UPDATES):
            states[policy] = adjusted(states[best], pa, slopes[k % 2][idx], model["amplitudes"][k])
        b = actual(states["blind"], labels)
        blind_choice = b[:, :, 1] > b[:, :, 0]
        for name, (p0, p1) in states.items():
            p = actual((p0, p1), labels)
            choice = p[:, :, 1] > p[:, :, 0]
            rev = (p0[:, :, 1] > p0[:, :, 0]) != (p1[:, :, 1] > p1[:, :, 0])
            val = choice_values(p, labels)
            np.add.at(values[name].T, group, (val * visible).T)
            logloss = -(labels[:, :, 1:] * np.log(p) + (1 - labels[:, :, 1:]) * np.log1p(-p)).mean(axis=2)
            error = p - labels[:, :, 1:]
            squared = (error**2).mean(axis=2)
            level = error.mean(axis=2)**2
            contrast = ((error[:, :, 0] - error[:, :, 1]) / 2)**2
            metrics[name] += np.stack([
                (visible & (choice != blind_choice)).sum(axis=1), (visible & rev).sum(axis=1),
                (visible * squared).sum(axis=1), (visible * logloss).sum(axis=1),
                (visible * level).sum(axis=1), (visible * contrast).sum(axis=1),
            ], axis=1)
    return n, values, metrics


def evaluate(panel, work, out):
    y = panel["long"]
    rows, comparisons, decompositions, stored, actions = [], [], [], {}, {}
    reference_tasks = reference_n = None
    reference_excess = None
    with (out / "dense-cold-development.csv").open() as fp:
        choices = {(r["target"], int(r["profile_positions"])): r for r in csv.DictReader(fp)}

    def compare(family, budget, name, diff, logloss):
        stored[family, budget, name] = diff, logloss
        mean, low, high = study.interval(logloss)
        comparisons.append(dict(target=family, profile_positions=budget, comparison=name,
                                opportunity_gain=diff.sum() / reference_n.sum(), **study.crossed_interval(diff, reference_n),
                                logloss_delta=mean, logloss_viewer_low=low, logloss_viewer_high=high))
    for family, budget in CASES:
        common = study.packs(work / f"cold-common-{family}-{budget}.npz")
        model = study.packs(work / f"cold-model-{family}-{budget}.npz")
        if reference_tasks is None:
            reference_tasks, reference_excess = common["tasks"], model["excess"]
        assert np.array_equal(common["tasks"], reference_tasks)
        if family == "long":
            assert np.array_equal(model["excess"], reference_excess)
        n, values, metrics = records(y, common, model, family)
        if reference_n is None:
            reference_n = n
        assert np.array_equal(n, reference_n)
        counts = n.sum(axis=1)
        best = str(model["best"])
        spec = dict(target=family, profile_positions=budget, best_broad=best, viewers=len(n),
                    candidate_pairs=n.shape[1], triplets=len(reference_tasks), complete_choices=n.sum(),
                    mean_donors=model["n"].sum(axis=2).mean(),
                    mean_known_profile=(y[EVALUATION][:, panel["items"][:budget]] >= 0).sum(axis=1).mean())
        for policy, matrix in values.items():
            summaries = (metrics[policy] / counts[:, None]).mean(axis=0)
            rates = matrix.sum(axis=1) / counts
            actions[family, budget, policy] = matrix, metrics[policy][:, 3] / counts
            rows.append(dict(**spec, policy=policy, selected_positive=rates.mean(),
                             opportunity_selected=matrix.sum() / counts.sum(),
                             switched_from_blind=summaries[0], switch_if_anchor_flipped=summaries[1],
                             brier=summaries[2], logloss=summaries[3]))
        contrasts = [("broad_minus_blind", "broad", "blind"), ("broad_minus_expected", "broad", "expected"),
                     ("agree_minus_always", "agree", "always")]
        contrasts.extend((f"{p}_minus_best", p, best) for p in UPDATES)
        for name, test, control in contrasts:
            compare(family, budget, name, values[test] - values[control], (metrics[test][:, 3] - metrics[control][:, 3]) / counts)
            if name in ("broad_minus_blind", "broad_minus_expected", "always_minus_best"):
                deltas = (metrics[test] - metrics[control]) / counts[:, None]
                assert np.allclose(deltas[:, 2], deltas[:, 4] + deltas[:, 5], atol=1e-12)
                summaries = {}
                for field, column in (("brier", 2), ("shared_level", 4), ("candidate_contrast", 5)):
                    mean, low, high = study.interval(deltas[:, column])
                    summaries.update({field: mean, f"{field}_viewer_low": low, f"{field}_viewer_high": high})
                decompositions.append(dict(target=family, profile_positions=budget, comparison=name, **summaries))
        for name, test, control in (("fallback_actual_minus_blind", "actual", "blind"),
                                    ("fallback_pair_minus_best", "pair", "best")):
            def selected(key):
                k, p = choices[family, budget][f"fallback_{key}"].split("/")
                return actions[family, int(k), p]

            value1, loss1 = selected(test)
            value0, loss0 = selected(control)
            compare(family, budget, name, value1 - value0, loss1 - loss0)
    for name in ("broad_minus_blind", "broad_minus_expected", "always_minus_best", "agree_minus_best"):
        d0, l0 = stored["long", 0, name]
        d512, l512 = stored["long", 512, name]
        compare("long", "0-vs-512", name, d0 - d512, l0 - l512)
    study.csv_table(out / "dense-cold-ranking.csv", rows)
    study.csv_table(out / "dense-cold-contrasts.csv", comparisons)
    study.csv_table(out / "dense-cold-brier.csv", decompositions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("develop", "evaluate"))
    parser.add_argument("--work", type=Path, default=study.WORK)
    parser.add_argument("--results", type=Path, default=study.HERE / "results")
    args = parser.parse_args()
    args.results.mkdir(parents=True, exist_ok=True)
    panel = rotate(study.packs(args.work / "panel.npz"))
    if args.stage == "develop":
        develop(panel, args.work, args.results)
    else:
        evaluate(panel, args.work, args.results)


if __name__ == "__main__":
    main()
