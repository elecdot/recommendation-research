"""Anonymous Jester choices, counted jointly for every allowed question.

Development uses only volume 1. The fixed decision tables are learned from
its first 16,384 rows after a seeded permutation, summarized separately from
the evaluation data. No individual information is exported from this file.
"""

import argparse
import csv
from pathlib import Path

import numpy as np

from ceiling import counts, empirical_opportunity, menu, upper_bound
from panel import decisions, fit_maxent, panel, raw3, space, tables, tag3, triples


TRAIN = 16384
D = 10
REPEATS = 64
SPLIT_SEED = 20261201
TAG_SEED = 19031856
AUDIT_SEED = 9126327
BET = {"half": .075, "all": .05}


def save(path, rows):
    with path.open("w", newline="") as f:
        wr = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        wr.writeheader()
        for row in rows:
            wr.writerow({k: f"{v:.12g}" if isinstance(v, float) else v
                         for k, v in row.items()})


def hist(x):
    ids = (x @ (1 << np.arange(x.shape[1]-1, -1, -1))).astype(int)
    return np.bincount(ids, minlength=2**x.shape[1])/len(x)


def context_values(prob, t):
    """Return [query, answer, candidate] joint masses, in original column order."""
    x = space(D)
    seen, unseen = menu(D, t)
    p = np.zeros((len(seen), 1 << t, D-t))
    code = 1 << np.arange(t-1, -1, -1)
    for j, (items, choices) in enumerate(zip(seen, unseen, strict=True)):
        answer = (x[:, items] @ code).astype(int)
        np.add.at(p[j], answer, prob[:, None]*x[:, choices])
    return p


def pick(values):
    return np.argmax(np.round(values, 12), axis=2)


def user_utilities(policy, t):
    """Expected reward given each complete profile for the uniform query."""
    base = space(D)
    seen, unseen = menu(D, t)
    ix = base[:, seen] @ (1 << np.arange(t-1, -1, -1))
    choices = unseen[np.arange(len(unseen))[None, :],
                     policy[np.arange(len(seen))[None, :], ix.astype(int)]]
    return base[np.arange(len(base))[:, None], choices].mean(axis=1)


def evaluate_choices(policy, t, odds):
    return float(user_utilities(policy, t) @ odds)


def paired_summary(policy, reference, t, test):
    prob = hist(test)
    a, b = (user_utilities(x, t) for x in (policy, reference))
    delta = prob @ (a-b)
    se = np.sqrt((prob @ ((a-b-delta)**2))/(len(test)-1))
    return dict(rate=prob @ a, excess=delta, paired_se=se,
                lower=delta-1.96*se, upper=delta+1.96*se,
                switched_cells=np.sum(policy != reference))


def training():
    pilot = panel(1)
    pilot = pilot[np.random.default_rng(SPLIT_SEED).permutation(len(pilot))]
    return pilot[:TRAIN], pilot[TRAIN:]


def experiment(train, test, tag, outdir, stage):
    """Top-1 from remaining 10-t candidates and all oracle ceilings."""
    prob = hist(test)
    original = hist(train)
    m = train.T @ train / len(train)
    predicted, err = fit_maxent(m)
    print("mode", stage, "cohort", tag, "n", len(test), "fit", err)
    rows = []
    ceilings = []
    base_order = m.diagonal()
    for t in (1, 2, 3, 4, 5, 6, 7, 8):
        observed = context_values(original, t)
        model = context_values(predicted, t)
        realized = context_values(prob, t)
        pair = pick(model)
        direct = pick(observed)
        hindsight = pick(realized)
        marginal = np.repeat(np.argmax(base_order[menu(D, t)[1]], axis=1)[:, None],
                             1 << t, axis=1)
        oracle = evaluate_choices(hindsight, t, prob)
        policies = {"marginal": marginal, "pair_entropy": pair, "raw": direct}
        if t == 2:
            # Check count-based computation without access to the 10-way law.
            third = predicted @ space(D)[:, triples(D)].prod(axis=1)
            np.testing.assert_allclose(model.reshape(-1, D-2), tables(m, third),
                                       atol=1e-6)
            np.testing.assert_allclose(observed.reshape(-1, D-2), tables(m, raw3(train)))
            assert np.array_equal(direct,
                                  decisions(tables(m, raw3(train)), "top").reshape(-1, 4))
        for name, policy in policies.items():
            summary = paired_summary(policy, pair, t, test)
            rows.append(dict(cohort=tag, n=len(test), t=t, policy=name, **summary,
                             oracle=oracle, room=oracle-summary["rate"]))
        # Audits use no profile before the seed fixes the audit subset.
        idx = np.random.default_rng([AUDIT_SEED, tag]).permutation(len(test))
        for role, indices in [("half", idx[:len(test)//2]), ("all", idx)]:
            audit = test[indices]
            _, gain, loss = counts(audit, pair, t)
            empirical = empirical_opportunity(gain, loss)
            if role == "all":
                assert abs(empirical - (oracle-evaluate_choices(pair, t, prob))) < 1e-11
            alpha = .05 / 2
            bound = upper_bound(len(audit), gain, loss, pair, alpha, BET[role])
            ceilings.append(dict(cohort=tag, t=t, measure=role, profiles=len(audit),
                                 beta=BET[role], alpha=alpha, empirical=empirical, ceiling=bound,
                                 complete_panel=oracle-evaluate_choices(pair, t, prob)))
    save(outdir / f"{stage}-{tag}-choices.csv", rows)
    save(outdir / f"{stage}-{tag}-audit.csv", ceilings)


def moment_records(train):
    """Freeze perturbations on the first data volume, independent of targets."""
    n = len(train)
    m = train.T @ train / n
    for g in (64, 256, 1024, 4096):
        for scheme in ("balanced", "small", "sample"):
            if scheme == "balanced":
                sizes = np.repeat(n//g, g)
            elif scheme == "small":
                sizes = np.r_[np.repeat(2, g-1), n-2*(g-1)]
            else:
                sizes = np.ones(g-1, dtype=int)
            start = np.cumsum(sizes) - sizes
            estimates = []
            for r in range(REPEATS):
                # Same profile permutation for every matched scheme and g.
                chosen = np.random.default_rng([TAG_SEED, r]).permutation(n)
                y = train[chosen[:sum(sizes)]]
                summary = np.add.reduceat(y, start, axis=0)
                estimates.append(tag3(m, summary, sizes))
            yield g, scheme, sizes, np.array(estimates)


def tagged(train, tests, outdir, stage):
    """Compare count releases with directly storing g-1 sampled profiles."""
    m = train.T @ train / len(train)
    me, _ = fit_maxent(m)
    ref = me @ space(D)[:, triples(D)].prod(axis=1)
    full = raw3(train)
    base = pick(tables(m, ref).reshape(-1, 4, D-2))
    target_tables = {k: context_values(hist(x), 2) for k, x in tests.items()}

    def evaluate(third, target):
        choices = decisions(tables(m, third), "top").reshape(base.shape)
        return np.take_along_axis(target, choices[..., None], axis=-1).sum()/len(target)

    rows = []
    for g, scheme, sizes, estimates in moment_records(train):
        # The single-person sample omits its residual cell. That cell's
        # single counts can be inferred from the diagonal of the pair table.
        inverse = np.sum(1/sizes) + (1/(len(train)-g+1) if scheme == "sample" else 0)
        rms = np.sqrt(np.mean((estimates-full)**2))
        for tag, target in target_tables.items():
            rates = np.array([evaluate(t, target) for t in estimates])
            rows.append(dict(cohort=tag, groups=g, scheme=scheme, replicates=REPEATS,
                             inverse_mass=inverse, rmse_to_training=rms,
                             rate_mean=rates.mean(), rate_sd=rates.std(ddof=1),
                             rate_mcse=rates.std(ddof=1)/np.sqrt(REPEATS),
                             full=evaluate(full, target), pair=evaluate(ref, target)))
    save(outdir / f"{stage}-tags.csv", rows)


def overrides(train, pilot, tests, outdir, stage):
    """Choose half of the cells in which raw profiles change the action."""
    n = len(train)
    model, _ = fit_maxent(train.T @ train/n)
    rows = []
    for t in (2, 5):
        pair = pick(context_values(model, t))
        mass = context_values(hist(train), t)
        rich = pick(mass)
        switch = (pair != rich)
        size = int(switch.sum())//2
        q = len(pair)
        ii, jj = np.indices(pair.shape)
        pos = ii, jj, rich
        source, win, lose = counts(pilot, pair, t)
        ranked = {
            "frequency": source,
            "train_value": mass[pos] - mass[ii, jj, pair],
            "pilot_value": win[pos] - lose[pos],
        }
        rules = {"all": rich}
        for name, priority in ranked.items():
            chosen = np.argsort(-np.where(switch, priority.round(12), -np.inf).ravel(),
                                kind="stable")[:size]
            policy = pair.copy()
            policy.flat[chosen] = rich.flat[chosen]
            assert np.sum(policy != pair) == size
            rules[name] = policy
        # This comparator can also spend its calibration sample on fitting
        # the empirical policy. It has no restriction to the changed cells.
        pooled = np.vstack((train, pilot))
        rules["refit_raw"] = pick(context_values(hist(pooled), t))
        combined, _ = fit_maxent(pooled.T @ pooled / len(pooled))
        rules["refit_pair"] = pick(context_values(combined, t))
        for tag, test in tests.items():
            _, gain, loss = counts(test, pair, t)
            for name, plan in rules.items():
                address = ii, jj, plan
                measured = paired_summary(plan, pair, t, test)
                up = gain[address].sum()/q
                down = loss[address].sum()/q
                assert abs(up-down-measured["excess"]) < 1e-11
                rows.append(dict(cohort=tag, t=t, policy=name, budget=size,
                                 forecast_win=win[address].sum()/q,
                                 forecast_loss=lose[address].sum()/q,
                                 realized_win=up, realized_loss=down, **measured))
    save(outdir / f"{stage}-overrides.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("dev", "confirm"))
    parser.add_argument("--output", type=Path, default=Path("panel_results"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    xtrain, dev = training()
    tests = {1: dev} if args.stage == "dev" else {i: panel(i) for i in (2, 3)}
    for tag, data in tests.items():
        experiment(xtrain, data, tag, args.output, args.stage)
    tagged(xtrain, tests, args.output, args.stage)
    overrides(xtrain, dev, tests, args.output, args.stage)
