"""KuaiRec fixed-table re-ranking study. Run prepare, develop, then evaluate."""

import argparse
import csv
import os
from pathlib import Path

# Modest laptop budget for all numerical libraries used in this process.
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "2"

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import t as student

from dense_data import (
    CALIBRATION, DEVELOPMENT, REFERENCE, SEED, TEST, conditions, donor_statistics,
    initial_predictions, make_tasks, observations, prepare, reference_means,
)


HERE = Path(__file__).resolve().parent
WORK = Path("artifacts/short-video-co-watch/dense")
FAMILIES = ("long", "repeat", "injected")
AMPLITUDES = (0.25, 0.5, 1.0, 2.0)
RANK_AMPLITUDES = (0, 0.125, 0.25, 0.5, 1, 2, 4)
POLICIES = ("base", "always", "agree")


def packs(path):
    with np.load(path) as packed:
        return dict(packed.items())


def csv_table(path, records):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        for row in records:
            writer.writerow({
                key: f"{value:.9f}" if isinstance(value, (float, np.floating)) else value
                for key, value in row.items()
            })


def item_context(panel, tasks, unit_profile):
    a, sides = tasks[:, 0, None], tasks[:, 1:]
    a_tags, side_tags = panel["tags"][a], panel["tags"][sides]
    overlap = np.minimum(a_tags, side_tags).sum(axis=2) / np.maximum(a_tags, side_tags).sum(axis=2)
    writer = (panel["author"][a] >= 0) & (panel["author"][a] == panel["author"][sides])
    length = -np.abs(np.log(panel["duration"][a] / panel["duration"][sides]))
    corr = np.einsum("utk,utk->tk", unit_profile[:, a], unit_profile[:, sides])
    return np.stack([overlap, writer, length, corr], axis=-1).astype(np.float32)


def feature_blocks(common, stats, users, idx):
    tasks = common["tasks"][idx]
    a, sides = tasks[:, 0], tasks[:, 1:]
    risk, strata = common["prediction"], common["strata"]
    pa = risk[users[:, None], a][:, :, None]
    pb = risk[users[:, None, None], sides]
    tendency = common["propensity"][users, None, None]
    layer = 3 * strata[users[:, None], a][:, :, None] + strata[users[:, None, None], sides]
    n, count_a, count_b = [stats[key][idx] for key in ("n", "a", "b")]
    total = n.sum(axis=2)
    total_a, total_b = count_a.sum(axis=2), count_b.sum(axis=2)
    marginal_a = (total_a + 0.5) / (total + 1)
    marginal_b = (total_b + 0.5) / (total + 1)
    row = np.arange(len(idx))[:, None]
    side = np.arange(2)
    local_n = n[row, side, layer]
    local_a = (count_a[row, side, layer] + 8 * marginal_a) / (local_n + 8)
    local_b = (count_b[row, side, layer] + 8 * marginal_b) / (local_n + 8)
    marginal_slope = (stats["expected"][idx] - total_a * total_b / total) / (
        8 + total_a * (1 - total_a / total)
    )
    overlap, writer, length, corr = common["context"][idx].transpose(2, 0, 1)
    constants = np.ones_like(pb)
    reference_b = common["rate"][sides]
    pre = [constants, pb, logit(pb), pa, tendency, reference_b, total / 600,
           marginal_b, marginal_a, local_b, local_a, overlap, writer, length, corr]
    response = [constants, pb, pa, tendency, reference_b, marginal_b, marginal_a,
                local_b, local_a, overlap, writer, length, corr, marginal_slope]

    def stack(features):
        return np.stack(np.broadcast_arrays(*features), axis=-1).astype(np.float32, copy=False)

    return stack(pre), stack(response), pa


def calibrated_model(y, common, stats, family):
    users = np.arange(CALIBRATION.start, CALIBRATION.stop)
    sample = np.random.default_rng(SEED + 5).choice(len(common["tasks"]), size=512, replace=False)
    x, target = [], []
    for batch in np.array_split(sample, 8):
        labels = observations(y, users, common["tasks"][batch], batch, family == "injected")
        visible = (labels >= 0).all(axis=2)
        pre, response, pa = feature_blocks(common, stats, users, batch)
        actual = (labels[:, :, 0, None] - pa)[:, :, :, None]
        design = np.concatenate([pre, response * actual], axis=-1)
        x.append(design[visible].reshape(-1, design.shape[-1]))
        target.append(labels[:, :, 1:][visible].ravel())
    x, target = np.concatenate(x).astype(np.float64), np.concatenate(target).astype(np.float64)
    mean, scale = x.mean(axis=0), x.std(axis=0)
    mean[0] = 0
    scale[scale < 1e-5] = 1
    x -= mean
    x /= scale

    def objective(coef):
        score = x @ coef
        loss = np.logaddexp(0, score).sum() - target @ score + 20 * (coef[1:] @ coef[1:])
        grad = x.T @ (expit(score) - target)
        grad[1:] += 40 * coef[1:]
        return loss / len(target), grad / len(target)

    fit = minimize(objective, np.zeros(x.shape[1]), jac=True, method="L-BFGS-B",
                   options={"maxiter": 200, "gtol": 1e-8, "ftol": 1e-12})
    if not fit.success:
        raise ValueError(f"base calibration did not converge: {fit.message}")
    coef = fit.x / scale
    coef[0] -= mean @ coef
    return coef.astype(np.float32)


def signals(stats):
    delta = stats["excess"]
    slope = delta.sum(axis=2, dtype=np.float64) / (8 + stats["denominator"])
    signs = np.where(np.abs(delta) < 1e-7, 0, np.sign(delta))
    agreement = signs[:, :, 0] * signs[:, :, 1] > 0
    return slope, slope * agreement, agreement


def baseline_and_response(common, stats, users, idx, coef):
    pre, response, pa = feature_blocks(common, stats, users, idx)
    cut = pre.shape[-1]
    return (pre @ coef[:cut]).astype(np.float64), (response @ coef[cut:]).astype(np.float64), pa.astype(np.float64)


def batched_tasks(tasks):
    for start in range(0, len(tasks), 96):
        yield np.arange(start, min(start + 96, len(tasks)))


def tune(y, common, stats, family, coef):
    users = np.arange(DEVELOPMENT.start, DEVELOPMENT.stop)
    tasks = common["tasks"]
    slopes = signals(stats)[:2]
    # Optimize viewer-weighted Brier loss over both alternatives.
    loss = np.zeros((2, len(AMPLITUDES), len(users)))
    counts = np.zeros(len(users))
    for idx in batched_tasks(tasks):
        labels = observations(y, users, tasks[idx], idx, family == "injected")
        visible = (labels >= 0).all(axis=2)
        fixed, update, pa = baseline_and_response(common, stats, users, idx, coef)
        residual = labels[:, :, 0, None] - pa
        base = expit(fixed + residual * update)
        counts += 2 * visible.sum(axis=1)
        for s, slope in enumerate(slopes):
            for k, amplitude in enumerate(AMPLITUDES):
                score = np.clip(base + amplitude * residual * slope[idx], 0.005, 0.995)
                loss[s, k] += (((score - labels[:, :, 1:]) ** 2).sum(axis=2) * visible).sum(axis=1)
    brier = (loss / counts).mean(axis=2)
    return np.array(AMPLITUDES)[brier.argmin(axis=1)], brier


def develop(work, panel):
    tasks = make_tasks(panel)
    for family in FAMILIES:
        y = panel["repeat"] if family == "repeat" else panel["long"]
        prediction, propensity, strata, unit = initial_predictions(y, panel)
        common = dict(
            tasks=tasks, prediction=prediction, propensity=propensity, strata=strata,
            context=item_context(panel, tasks, unit), rate=reference_means(y[REFERENCE]).astype(np.float32),
        )
        np.savez(work / f"common-{family}.npz", **common)
        by_condition = donor_statistics(y, prediction, propensity, strata, tasks, family)
        for (kind, budget), stats in by_condition.items():
            coef = calibrated_model(y, common, stats, family)
            amplitudes, brier = tune(y, common, stats, family, coef)
            np.savez(work / f"model-{family}-{kind}-{budget}.npz",
                     **stats, coef=coef, amplitudes=amplitudes, brier=brier)
            print(f"{family} {kind} {budget} development ampl={amplitudes} Brier={brier.min(axis=1)}", flush=True)


def replay(y, common, model, dates, family, population, rank_amplitudes=None):
    tasks = common["tasks"]
    users = np.arange(population.start, population.stop)
    always, agree, _ = signals(model)
    effects = dict(base=np.zeros_like(always), always=model["amplitudes"][0] * always,
                   agree=model["amplitudes"][1] * agree)
    if rank_amplitudes is not None:
        effects.update(rank_always=rank_amplitudes[0] * always, rank_agree=rank_amplitudes[1] * agree)
    fields = ("count", "value", "changed", "reversal", "anchor_value", "brier", "logloss",
              "dated_count", "dated_value", "positive_count", "positive_value", "negative_value",
              "single_blind_value", "oracle", "discordant")
    totals = {method: {key: np.zeros(len(users)) for key in fields} for method in effects}
    for idx in batched_tasks(tasks):
        batch = tasks[idx]
        labels = observations(y, users, batch, idx, family == "injected")
        visible = (labels >= 0).all(axis=2)
        date = dates[users[:, None, None], batch]
        dated = visible & (date[:, :, 0] > 0) & (date[:, :, 0] < date[:, :, 1]) & (date[:, :, 0] < date[:, :, 2])
        positive = labels[:, :, 0] == 1
        fixed, update, pa = baseline_and_response(common, model, users, idx, model["coef"])
        b0, b1 = expit(fixed - pa * update), expit(fixed + (1 - pa) * update)
        for method, effect in effects.items():
            p0 = np.clip(b0 - pa * effect[idx], 0.005, 0.995)
            p1 = np.clip(b1 + (1 - pa) * effect[idx], 0.005, 0.995)
            choose0, choose1 = p0[:, :, 1] > p0[:, :, 0], p1[:, :, 1] > p1[:, :, 0]
            choice = np.where(positive, choose1, choose0)
            if method == "base":
                base_choice = choice
            left, right = labels[:, :, 1], labels[:, :, 2]
            value = np.where(choice, right, left)
            hidden = pa[:, :, 0] * np.where(choose1, right, left) + (1 - pa[:, :, 0]) * np.where(choose0, right, left)
            unknown_score = pa * p1 + (1 - pa) * p0
            blind_value = np.where(unknown_score[:, :, 1] > unknown_score[:, :, 0], right, left)
            scores = np.where(positive[:, :, None], p1, p0)
            sides = labels[:, :, 1:]
            brier = ((scores - sides) ** 2).mean(axis=2)
            logloss = -(sides * np.log(scores) + (1 - sides) * np.log1p(-scores)).mean(axis=2)
            row = totals[method]
            for key, values in (
                ("count", visible), ("value", value * visible), ("changed", (choice != base_choice) & visible),
                ("reversal", (choose0 != choose1) & visible), ("anchor_value", (value - hidden) * visible),
                ("brier", brier * visible), ("logloss", logloss * visible), ("dated_count", dated),
                ("dated_value", value * dated), ("positive_count", visible & positive),
                ("positive_value", value * visible * positive), ("negative_value", value * visible * ~positive),
                ("single_blind_value", blind_value * visible), ("oracle", np.maximum(left, right) * visible),
                ("discordant", (left != right) & visible),
            ):
                row[key] += values.sum(axis=1)
    return totals


def avg(numerator, denominator):
    return np.divide(numerator, denominator, out=np.full_like(numerator, np.nan), where=denominator > 0)


def interval(effects):
    sample = effects[np.isfinite(effects)]
    mean = sample.mean()
    half = student.ppf(0.975, len(sample) - 1) * sample.std(ddof=1) / np.sqrt(len(sample))
    return float(mean), float(mean - half), float(mean + half)


def rank_tune(y, common, model, family):
    users = np.arange(DEVELOPMENT.start, DEVELOPMENT.stop)
    tasks = common["tasks"]
    slopes = signals(model)[:2]
    sums = np.zeros((2, len(RANK_AMPLITUDES), len(users)))
    counts = np.zeros(len(users))
    for idx in batched_tasks(tasks):
        labels = observations(y, users, tasks[idx], idx, family == "injected")
        visible = (labels >= 0).all(axis=2)
        fixed, update, pa = baseline_and_response(common, model, users, idx, model["coef"])
        residual = labels[:, :, 0, None] - pa
        base = expit(fixed + residual * update)
        counts += visible.sum(axis=1)
        for s, slope in enumerate(slopes):
            for k, amplitude in enumerate(RANK_AMPLITUDES):
                scores = np.clip(base + amplitude * residual * slope[idx], 0.005, 0.995)
                chosen = np.where(scores[:, :, 1] > scores[:, :, 0], labels[:, :, 2], labels[:, :, 1])
                sums[s, k] += (chosen * visible).sum(axis=1)
    values = (sums / counts).mean(axis=2)
    return np.array(RANK_AMPLITUDES)[values.argmax(axis=1)], values.max(axis=1) - values[:, 0]


def development_precision(work, out, panel):
    out.mkdir(parents=True, exist_ok=True)
    records = []
    for family in FAMILIES:
        common = packs(work / f"common-{family}.npz")
        y = panel["repeat"] if family == "repeat" else panel["long"]
        for kind, budget in conditions(family):
            model = packs(work / f"model-{family}-{kind}-{budget}.npz")
            rank_amplitudes, rank_gains = rank_tune(y, common, model, family)
            np.save(work / f"rank-{family}-{kind}-{budget}.npy", rank_amplitudes)
            totals = replay(y, common, model, panel["date"], family, DEVELOPMENT)
            base = totals["base"]
            for k, method in enumerate(POLICIES[1:]):
                row = totals[method]
                effects = avg(row["value"] - base["value"], base["count"])
                holdout = TEST.stop - TEST.start
                half = student.ppf(0.975, holdout - 1) * np.nanstd(effects, ddof=1) / np.sqrt(holdout)
                records.append(dict(
                    target=family, sampling=kind, donors=budget * 2 if budget else "all", policy=method,
                    amplitude=model["amplitudes"][k], dev_viewers=int(np.isfinite(effects).sum()),
                    dev_gain=np.nanmean(effects), projected_holdout_half95=half,
                    dev_brier_delta=avg(row["brier"] - base["brier"], base["count"]).mean(),
                    rank_amplitude=rank_amplitudes[k], dev_rank_tuned_gain=rank_gains[k],
                ))
    csv_table(out / "dense-development.csv", records)


def evaluate(work, out, panel):
    out.mkdir(parents=True, exist_ok=True)
    outcomes, audiences, contrasts, gains, audits, rank_rows = [], [], [], {}, [], []
    for family in FAMILIES:
        common = packs(work / f"common-{family}.npz")
        tasks = common["tasks"]
        y = panel["repeat"] if family == "repeat" else panel["long"]
        for kind, budget in conditions(family):
            model = packs(work / f"model-{family}-{kind}-{budget}.npz")
            rank_amplitudes = np.load(work / f"rank-{family}-{kind}-{budget}.npy")
            totals = replay(y, common, model, panel["date"], family, TEST, rank_amplitudes)
            base = totals["base"]
            counts = base["count"]
            mean_n = model["n"].sum(axis=2).mean()
            _, _, sign = signals(model)
            spec = dict(target=family, sampling=kind, donors=2 * budget if budget else "all")
            audiences.append(dict(**spec, triplets=len(tasks), candidate_pairs=len(np.unique(tasks[:, 1:], axis=0)),
                                  donor_mean=float(mean_n), favored_fraction=float(model["affinity"].mean()),
                                  same_sign_fraction=float(sign.mean()), test_viewers=int((counts > 0).sum()),
                                  choices=int(counts.sum()), later_date_choices=int(base["dated_count"].sum()),
                                  anchor_positive_fraction=avg(base["positive_count"], counts).mean(),
                                  candidates_response_differs=avg(base["discordant"], counts).mean(),
                                  hindsight_ceiling=avg(base["oracle"], counts).mean()))
            for p, method in enumerate(POLICIES):
                row = totals[method]
                gain = avg(row["value"] - base["value"], counts)
                gains[family, kind, budget, method] = gain
                mean, low, high = interval(gain)
                outcomes.append(dict(
                    **spec, policy=method, amplitude=0 if p == 0 else model["amplitudes"][p - 1],
                    selected_positive=avg(row["value"], counts).mean(), gain=mean, low95=low, high95=high,
                    opportunity_gain=(row["value"].sum() - base["value"].sum()) / counts.sum(),
                    switch_from_base=avg(row["changed"], counts).mean(), switch_if_anchor_flipped=avg(row["reversal"], counts).mean(),
                    observed_minus_unrevealed=avg(row["anchor_value"], counts).mean(),
                    observed_minus_single_blind=avg(row["value"] - row["single_blind_value"], counts).mean(),
                    brier=avg(row["brier"], counts).mean(), logloss=avg(row["logloss"], counts).mean(),
                ))
                dated = avg(row["dated_value"] - base["dated_value"], base["dated_count"])
                early, late = interval(dated)[1:]
                revealed = interval(avg(row["anchor_value"] - base["anchor_value"], counts))
                flips = avg(row["changed"], counts)
                conditional = gain.mean() / flips.mean() if flips.mean() else 0
                influence = (gain - conditional * flips) / flips.mean() if flips.mean() else np.zeros_like(gain)
                switch_ci = interval(influence)
                audits.append(dict(**spec, policy=method, earlier_anchor_viewers=int(np.isfinite(dated).sum()),
                                   earlier_anchor_gain=np.nanmean(dated), low95=early, high95=late,
                                   anchor_reveal_gain_vs_base=revealed[0], reveal_low95=revealed[1], reveal_high95=revealed[2],
                                   gain_given_switch=conditional, switch_low95=conditional + switch_ci[1], switch_high95=conditional + switch_ci[2],
                                   given_positive_gain=np.nanmean(avg(row["positive_value"] - base["positive_value"], base["positive_count"])),
                                   given_negative_gain=np.nanmean(avg(row["negative_value"] - base["negative_value"], counts - base["positive_count"]))))
            for k, method in enumerate(POLICIES[1:]):
                row = totals[f"rank_{method}"]
                mean, low, high = interval(avg(row["value"] - base["value"], counts))
                rank_rows.append(dict(**spec, policy=method, amplitude=rank_amplitudes[k], gain=mean,
                                      low95=low, high95=high, switch_from_base=avg(row["changed"], counts).mean()))
            mean, low, high = interval(gains[family, kind, budget, "agree"] - gains[family, kind, budget, "always"])
            contrasts.append(dict(**spec, comparison="agree_minus_always", gain=mean, low95=low, high95=high))
            if kind == "targeted":
                for method in POLICIES[1:]:
                    mean, low, high = interval(gains[family, kind, budget, method] - gains[family, "uniform", budget, method])
                    contrasts.append(dict(**spec, comparison=f"{method}_gain_targeted_minus_uniform", gain=mean, low95=low, high95=high))
    csv_table(out / "dense-ranking.csv", outcomes)
    csv_table(out / "dense-audiences.csv", audiences)
    csv_table(out / "dense-contrasts.csv", contrasts)
    csv_table(out / "dense-sensitivity.csv", audits)
    csv_table(out / "dense-rank-tuned.csv", rank_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "develop", "precision", "evaluate"))
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args.work)
        return
    panel = packs(args.work / "panel.npz")
    if args.stage == "develop":
        develop(args.work, panel)
    elif args.stage == "precision":
        development_precision(args.work, args.results, panel)
    else:
        evaluate(args.work, args.results, panel)


if __name__ == "__main__":
    main()
