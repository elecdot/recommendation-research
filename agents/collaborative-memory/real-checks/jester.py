"""Independent two-answer decisions and audits. Only aggregate results leave memory."""

import csv
from itertools import combinations, product
from math import expm1, log, sqrt
from pathlib import Path

import numpy as np
from scipy.special import softmax
from scipy.stats import hypergeom

from jester_inputs import ratings

REPORTS = Path("agents/collaborative-memory/aggregation/panel_results")


def check(file, match, **expected):
    with (REPORTS / (file + ".csv")).open() as stream:
        row, = [r for r in csv.DictReader(stream)
                if all(r[k] == str(v) for k, v in match.items())]
    for key, value in expected.items():
        tolerance = 1e-8 if key.startswith("early_me") else 5e-11
        assert abs(float(row[key]) - value) < tolerance, (file, match, key, row[key], value)


def fit(x):
    # Damped Newton in {0,1} coordinates. Solve the moment equations to high precision.
    d = x.shape[1]
    states = ((np.arange(2**d)[:, None] >> np.arange(d)) & 1).astype(np.int32)
    a, b = np.triu_indices(d)
    features = (states[:, a]*states[:, b]).astype(float)
    target = np.mean(x[:, a]*x[:, b], axis=0)
    theta = np.zeros(len(a))
    for _ in range(150):
        p = softmax(features @ theta)
        mean = p @ features
        if np.max(np.abs(target-mean)) < 1e-13:
            return states, p
        cov = (features.T*p) @ features - np.outer(mean, mean)
        step = np.linalg.solve(cov, target - mean)
        theta += step / max(1., np.max(np.abs(features @ step)) / 1.5)
    raise ArithmeticError("No convergence")


def cells(x, t, weights=None):
    """Direct counts by question set, observed pattern and remaining candidate."""
    d = x.shape[1]
    details = []
    for obs in combinations(range(d), t):
        code = x[:, obs] @ (1 << np.arange(t-1, -1, -1))
        available = np.array([i for i in range(d) if i not in obs])
        hits = np.zeros((1 << t, len(available)))
        for j, k in enumerate(available):
            values = x[:, k] if weights is None else x[:, k]*weights
            hits[:, j] = np.bincount(code, weights=values, minlength=1 << t)
        details.append((hits, available, np.bincount(code, minlength=1 << t), code))
    return tuple(np.stack(column) for column in zip(*details))


def pair_rule(x, t):
    support, odds = fit(x)
    return cells(support, t, odds)[0].round(12).argmax(axis=2)


def reward(x, policy, options, patterns):
    out = np.zeros((len(policy), len(x)), dtype=np.int8)
    for j, candidates in enumerate(options):
        out[j] = x[np.arange(len(x)), candidates[policy[j, patterns[j]]]]
    return out


def summary(r):
    z = r.mean(axis=0)
    return z.mean(), z.std(ddof=1) / sqrt(len(z))


def opportunity(x, policy, bet):
    hits, choices, _, codes = cells(x, 2)
    n, h = len(x), len(choices)
    incumbent = reward(x, policy, choices, codes)
    # Explicitly maximize over all 8^4-1 non-identical maps, for each question pair.
    maps = np.array(list(product(range(8), repeat=4)))
    best = []
    for j, group in enumerate(choices):
        diff = x[:, group] - incumbent[j, :, None]
        score = np.array([-np.log(1-bet*diff[codes[j] == k]).sum(axis=0)/n
                          for k in range(4)])
        alt = maps[(maps != policy[j]).any(axis=1)]
        best.append(score[np.arange(4)[None, :], alt].sum(axis=1).max())
    gains = sorted(best, reverse=True)
    ceilings = [0.] + [-expm1(log(.025)/n - sum(gains[:k])/k)*k/(h*bet)
                       for k in range(1, h+1)]
    empirical = hits.max(axis=2).sum() / (n*h) - incumbent.mean()
    return empirical, min(1., max(ceilings)), int(np.argmax(ceilings))


def compare(train, dev, tests, t):
    pair = pair_rule(train, t)
    direct = cells(train, t)[0]
    empirical = direct.argmax(axis=2)
    changed = np.argwhere(empirical != pair)
    assert len(changed) == {2: 8, 5: 1296}[t]
    pilot_hits, _, freq, _ = cells(dev, t)
    ij = np.indices(pair.shape)

    def gain(hits):
        return hits[*ij, empirical] - hits[*ij, pair]

    def select(priority):
        policy = pair.copy()
        order = sorted(map(tuple, changed), key=lambda ij: -priority[ij])
        for cell in order[:len(changed)//2]:
            policy[cell] = empirical[cell]
        return policy

    policies = dict(frequency=select(freq), pilot_value=select(gain(pilot_hits)),
                    train_value=select(gain(direct)), all=empirical)
    pooled = np.concatenate([train, dev])
    refit_pair = pair_rule(pooled, t)
    for v, x in enumerate(tests, 2):
        hits, candidates, _, code = cells(x, t)
        incumbent = reward(x, pair, candidates, code)
        common = reward(x, policies["frequency"], candidates, code)
        rich = reward(x, empirical, candidates, code)
        mean, se = summary(rich - incumbent)
        oracle = hits.max(axis=2).sum()/(len(pair)*len(x))
        check(f"confirm-{v}-choices", dict(t=t, policy="raw"), rate=rich.mean(),
              excess=mean, paired_se=se, oracle=oracle)
        print("volume, revealed", v, t, "net and SE per 1000", mean*1000, se*1000)
        for name, policy in policies.items():
            target = reward(x, policy, candidates, code)
            diff, std = summary(target - incumbent)
            check("confirm-overrides", dict(cohort=v, t=t, policy=name),
                  rate=target.mean(), excess=diff, paired_se=std,
                  realized_win=(target > incumbent).mean(), realized_loss=(target < incumbent).mean())
            if name in ("pilot_value", "train_value"):
                m, e = summary(target-common)
                print(name, "against frequency, net and 95% per 1000",
                      1000*np.array([m, m-1.96*e, m+1.96*e]))
        refitted = reward(x, refit_pair, candidates, code)
        check("confirm-overrides", dict(cohort=v, t=t, policy="refit_pair"),
              excess=(refitted-incumbent).mean())
        if t == 2:
            first, last = np.array_split(np.random.default_rng([9126327, v]).permutation(len(x)), 2)
            assert not set(first) & set(last)
            fresh = pair_rule(x[first], 2)
            refit = reward(x, fresh, candidates, code)
            check("disjoint", dict(cohort=v), first_half_direct=(rich-incumbent)[:, first].mean(),
                  actual=(rich-incumbent)[:, last].mean(),
                  target_pair_refit_change=(refit-incumbent)[:, last].mean())
            for role, data, bet in (("half", x[first], .075), ("all", x, .05)):
                actual, ceiling, size = opportunity(data, pair, bet)
                check(f"confirm-{v}-audit", dict(t=t, measure=role), empirical=actual,
                      ceiling=ceiling, complete_panel=oracle-incumbent.mean())
                print(role, "audited ceiling and maximizing L", ceiling, size)
    return pair, empirical


def groups(train, tests):
    # Check the displayed 1,024-group experiment, including the sample's implicit residual.
    n, d = train.shape
    k = 1024
    matrix = train.T @ train / n
    mean = np.diag(matrix)
    queries = np.array(list(combinations(range(d), 2)))
    targets = [cells(y, 2)[:2] for y in tests]
    options = targets[0][1]
    a, b = queries[:, 0, None], queries[:, 1, None]
    ac = matrix[a, options]
    bc = matrix[b, options]
    tri = tuple(np.array(list(combinations(range(d), 3))).T)
    true = (train[:, tri[0]] * train[:, tri[1]] * train[:, tri[2]]).mean(axis=0)
    offset = (mean[a]*bc + mean[b]*ac + mean[options]*matrix[a, b]
              - 2*mean[a]*mean[b]*mean[options])
    for rule in ("balanced", "small", "sample"):
        estimates = []
        for j in range(64):
            rng = np.random.default_rng([19031856, j])
            centered = train[rng.permutation(n)] - mean
            if rule == "sample":
                z = centered[:k-1]
                weights = np.full(k-1, 1/(k-1))
            else:
                size = 16 if rule == "balanced" else 2
                sizes = np.full(k, size)
                sizes[-1] = n - size*(k-1)
                z = np.add.reduceat(centered, np.cumsum(sizes) - sizes, axis=0)
                scale = (n-sizes)*(n-2*sizes)/((n-1)*(n-2))
                weights = (scale/sizes**2)/np.sum(scale**2/sizes)
            central = np.einsum("i,ij,ik,il->jkl", weights, z, z, z)
            estimates.append(central[a, b, options]+offset)
        estimates = np.asarray(estimates)
        distinct = b < options
        error = np.sqrt(np.mean((estimates[:, distinct] - true)**2))
        joint = np.stack([mean[options]-ac-bc+estimates, bc-estimates, ac-estimates, estimates], axis=2)
        actions = joint.round(12).argmax(axis=3)
        for v, (hits, _) in enumerate(targets, 2):
            result = hits[np.arange(45)[None, :, None], np.arange(4)[None, None, :], actions]
            rates = result.sum(axis=(1, 2))/(45*len(tests[v-2]))
            check("confirm-tags", dict(cohort=v, groups=k, scheme=rule),
                  rmse_to_training=error, rate_mean=rates.mean(), rate_mcse=rates.std(ddof=1)/8)
            print(rule, v, "triple RMSE and mean rate", error, rates.mean())



def low_orders(x, pair, rich, options):
    # Expand (z_j - z_k)(1 + a*z_s)(1 + b*z_t)/8 for each changed answer cell.
    z = 2*x.astype(float)-1
    one, two = z.mean(axis=0), z.T @ z / len(z)
    questions = list(combinations(range(z.shape[1]), 2))
    result = np.zeros(2)
    for q, pattern in np.argwhere(pair != rich):
        s, t = questions[q]
        a, b = 2*(pattern//2)-1, 2*(pattern%2)-1
        j, k = options[q, rich[q, pattern]], options[q, pair[q, pattern]]
        result[0] += one[j] - one[k]
        result[1] += a*(two[s, j]-two[s, k]) + b*(two[t, j]-two[t, k])
    return result/(8*len(questions))


def transfer(train, pilot, early, test, tag):
    pair = pair_rule(train, 2)
    rich = cells(train, 2)[0].argmax(axis=2)
    assert np.sum(pair != rich) == 7
    hits, options, test_freq, code = cells(test, 2)
    base = reward(test, pair, options, code)
    upper = hits.max(axis=2).sum()/base.size - base.mean()
    left, right = summary(reward(test, rich, options, code)-base)

    def contrast(x, odds=None):
        _, _, _, labels = cells(x, 2)
        effect = reward(x, rich, options, labels) - reward(x, pair, options, labels)
        return effect.mean() if odds is None else effect.mean(axis=0) @ odds

    estimate = contrast(pilot)
    old = low_orders(pilot, pair, rich, options)
    correction = low_orders(early, pair, rich, options) - old
    projected = contrast(*fit(early))
    empirical = cells(early, 2)[0]
    updated = reward(test, pair_rule(early, 2), options, code)
    full = reward(test, empirical.argmax(axis=2), options, code)
    popular = np.repeat(early.mean(axis=0)[options].argmax(axis=1)[:, None], 4, axis=1)
    simple = reward(test, popular, options, code)
    tied = (empirical == empirical.max(axis=2, keepdims=True)).sum(axis=2) > 1
    print(tag, "old decision contrast, SE, updated pair, empirical, popularity per 1000",
          1000*np.array([left, right, (updated-base).mean(), (full-base).mean(), (simple-base).mean()]),
          "empirical ties", tied.sum(), test_freq[tied].sum()/base.size)
    if tag in (3, 4, "signs"):
        table = "transfer-offscale" if tag == "signs" else "transfer-later"
        check(table, dict(tag=4 if tag == "signs" else tag, t=2),
              old=estimate, update_1=estimate+correction[0],
              update_2=estimate+correction.sum(), early_me=projected,
              early_me_plus_offset=projected+estimate-contrast(*fit(pilot)),
              early_empirical=contrast(early), actual=left, actual_se=right,
              baseline=base.mean(), refit_pair=(updated-base).mean(), refit_raw=(full-base).mean(),
              raw_minus_pair=(full-updated).mean(), oracle=upper)


def sensitivity(x, pair, raw, name):
    _, options, _, code = cells(x, 2)
    a, b = (reward(x, p, options, code) for p in (pair, raw))
    print(name, len(x), "rates", a.mean(), b.mean(), "delta and SE per 1000",
          np.multiply(summary(b-a), 1000), "wins losses", (b > a).sum(), (b < a).sum())


def counterexample():
    # One question set and one possible change. The bound covers the population,
    # while extrapolating it to the unobserved complement can fail above alpha.
    alpha, bet = .025, .075
    successes = np.arange(1001)
    score = (-successes*np.log(1-bet) - (1000-successes)*np.log(1+bet))/1000
    upper = np.clip(-np.expm1(log(alpha)/1000 - score)/bet, 0, 1)
    complement = 2*(1250-successes)/1000-1
    p = hypergeom.pmf(successes, 2000, 1250, 1000)
    assert p[upper < .25].sum() < alpha < p[upper < complement].sum()
    print("complement counterexample", upper[604], complement[604], p[upper < complement].sum())


def run():
    counterexample()
    old = []
    for i in (1, 2, 3):
        x, _, valid = ratings(i)
        old.append((x[valid] > 0).astype(int))
    order = np.random.default_rng(20261201).permutation(len(old[0]))
    train, pilot = old[0][order[:16384]], old[0][order[16384:]]
    assert not set(order[:16384]) & set(order[16384:])
    pair, rich = compare(train, pilot, old[1:], 2)
    compare(train, pilot, old[1:], 5)
    groups(train, old[1:])
    narrow = train[:, 1:-1]
    dev = pilot[:, 1:-1]
    for tag in (3, 4):
        raw, counts, valid = ratings(tag, later=True)
        x = (raw[:, 1:-1] > 0).astype(int)

        def split(eligible):
            ids = np.flatnonzero(eligible)
            perm = np.random.default_rng([81319, tag]).permutation(len(ids))
            return np.array_split(ids[perm], 2)

        first, last = split(valid)
        assert not set(first) & set(last)
        transfer(narrow, dev, x[first], x[last], tag)
        if tag == 3:
            assert valid.all()
            keep = (np.abs(raw) <= 10).all(axis=1)
            sensitivity((raw[keep] > 0).astype(int), pair, rich, "ten answers available")
            small = pair_rule(narrow, 2)
            direct = cells(narrow, 2)[0].argmax(axis=2)
            for name, use in [("same subset, eight", keep), ("under 15", counts < 15),
                              ("15-35", (counts >= 15) & (counts < 36)), ("36+", counts >= 36)]:
                sensitivity(x[use], small, direct, name)
        else:
            complete = (raw[:, 1:-1] != 99).all(axis=1)
            a, b = split(complete)
            print("held-out overlap after inclusion", len(set(last) & set(b)))
            transfer(narrow, dev, x[a], x[b], "signs")
            # Preserve every original row's side and put one extra row on each side.
            extra = np.flatnonzero(complete & ~valid)
            for i, j in (extra, extra[::-1]):
                transfer(narrow, dev, x[np.r_[first, i]], x[np.r_[last, j]], "same split plus two")


if __name__ == "__main__":
    run()
