"""Fixed-card evaluation of two real-valued objectives, without outcomes at selection."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb

import numpy as np

import bilateral
import design
import exact
import learn

# The first two are the primary comparisons. Values are probabilities.
PAIRS = {
    "discovery": ("forward", "backward"),
    "replacement": ("product_change", "product"),
    "three": ("three_forward", "three_backward"),
    "uniform": ("uniform_change", "uniform"),
    "interest": ("interest_change", "interest"),
    "concentrated": ("strong_change", "strong"),
    "random_three": ("triple", "uniform"),
    "graph_vs_triples": ("uniform_change", "triple"),
    "direct": ("top_product", "product_change"),
    "first_fixed": ("direct_second", "product_change"),
    "given": ("top_given", "product_change"),
    "accept": ("top_interest", "product_change"),
    "projected_search": ("projected_forward", "projected_backward"),
    "raw_search": ("raw_forward", "raw_backward"),
    "projected_replacement": ("projected_change", "product"),
    "raw_replacement": ("raw_change", "product"),
    "projection_effect": ("projected_change", "raw_change"),
}
PRIMARY = ("discovery", "replacement")
OUTCOMES = ("any_mutual", "second_mutual", "reverse_checks", "any_yes")
TOL = 1e-9


def policies(features, fits):
    """All choices use only summaries of other dyads."""
    a, r = design.rates(features)
    joint = a * r
    cost = np.outer(a, joint) - np.outer(joint, a)
    result = {}
    for name in ("uniform", "interest", "product", "strong"):
        b, alt = exact.policies(features, name)
        design.validate(alt, b[0])
        result[name] = b
        result[name + "_change"] = alt
    cycle = design.feature_cycle(features)
    result["forward"], result["backward"] = design.oriented_pair(features, cycle)
    result["three_forward"], result["three_backward"] = design.oriented_pair(
        features, design.feature_cycle(features, 3)
    )
    result["triple"] = design.triangle(cost)
    result["top_interest"] = design.two_step(design.greedy(a))
    result["top_product"] = design.two_step(design.greedy(joint))
    result["top_given"] = design.two_step(design.greedy(r))
    result["direct_second"] = design.two_step(design.greedy(joint, joint / joint.sum()))
    for label in ("raw", "projected"):
        score = learn.scorer(fits[label])
        _, result[label + "_change"] = exact.policies(
            features, "product", score_matrix=score
        )
        result[label + "_forward"], result[label + "_backward"] = design.oriented_pair(
            features, design.feature_cycle(features, score_matrix=score)
        )
    for p in result.values():
        design.validate(p)
    return result, len(cycle)


def any_at_two(policy, x, z):
    """Compute from the complement, independent of the main score implementation."""
    path = policy[x, np.arange(len(x))]
    fail = 1 - x * z
    return 1 - fail @ path @ fail


def report_law(policy, x):
    """Rows give first answer, columns give second answer."""
    selector = np.stack([1 - x, x])
    return np.einsum("ai,aij,bj->ab", selector, policy, selector)


def requests(policy, x):
    """Expected reverse label lookups by candidate, one focal query at a time."""
    path = policy[x, np.arange(len(x))]
    return x * (path.sum(axis=1) + path.sum(axis=0))


def one_peer(event, u):
    """Uniform over peers sharing at least one partner. Others' cards remain hidden."""
    peers = set().union(*(set(event[j]) for j in event[u])) - {u}
    if not peers:
        return 0.0, 0.0, 0.0
    gaps = []
    for peer in sorted(peers):
        f, ids = design.problem(event, u, panel={peer})
        x, z = np.array([event[u][i] for i in ids], dtype=int).T
        left, right = design.oriented_pair(f, design.feature_cycle(f))
        base, alt = exact.policies(f, "product")
        gaps.append(
            (
                any_at_two(left, x, z) - any_at_two(right, x, z),
                any_at_two(alt, x, z) - any_at_two(base, x, z),
                sum(a.asked for a in f),
            )
        )
    return np.mean(gaps, axis=0)


def assess_event(event, fits):
    """No individual rows leave this function."""
    profiles = []
    loads = {key: Counter() for contrast in PRIMARY for key in PAIRS[contrast]}
    for u, row in event.items():
        if len(row) < 2:
            continue
        features, ids = design.problem(event, u)
        plans, size = policies(features, fits)
        # Unseal the focal responses for evaluation after all policies are specified.
        x, z = np.array([row[j] for j in ids], dtype=int).T
        a, r = design.rates(features)
        observed = {
            name: design.payoffs(policy, x, z) for name, policy in plans.items()
        }
        expected = {
            name: design.payoffs(policy, a, r) for name, policy in plans.items()
        }
        for name, policy in plans.items():
            assert abs(observed[name][0] - any_at_two(policy, x, z)) < TOL
            assert abs(report_law(policy, x).sum() - 1) < TOL
            if name in loads:
                load = requests(policy, x)
                assert abs(load.sum() - observed[name][2]) < TOL
                loads[name].update(dict(zip(ids, load, strict=True)))
        result = {}
        for name, pay in observed.items():
            for field, value in zip(OUTCOMES, pay, strict=True):
                result["level." + name + "." + field] = value
        for contrast, (left, right) in PAIRS.items():
            gap = observed[left] - observed[right]
            forecast = expected[left] - expected[right]
            d = gap[0]
            for stat, value in zip(OUTCOMES, gap, strict=True):
                result["gap." + contrast + "." + stat] = value
            result["anticipated." + contrast] = forecast[0]
            result["improve." + contrast] = int(d > TOL)
            result["decrease." + contrast] = int(d < -TOL)
            if contrast not in ("direct", "first_fixed", "given", "accept"):
                for a0, b0 in zip(plans[left], plans[right], strict=True):
                    diff = a0 - b0
                    assert (
                        np.abs(diff + diff.T).max() < TOL
                        and np.abs(diff.sum(axis=1)).max() < TOL
                    )
                residual = report_law(plans[left], x) - report_law(plans[right], x)
                assert np.abs(residual).sum() < TOL
                assert abs(gap[1] - d) < TOL and np.abs(gap[2:]).max() < TOL
                assert abs(d) <= 2 / 3 + TOL
                if contrast in (
                    "discovery",
                    "replacement",
                    "uniform",
                    "interest",
                    "concentrated",
                    "three",
                    "random_three",
                    "graph_vs_triples",
                ):
                    assert forecast[0] >= -TOL
                if len(set(x + x * z)) < 3:
                    assert abs(d) < TOL
        # A sensitivity analysis with much less information on other dyads.
        ds, rs, dc = one_peer(event, u)
        result["onepeer.discovery"] = ds
        result["onepeer.replacement"] = rs
        result["onepeer.other_dyads"] = dc
        result["cycle_used"] = int(size > 0)
        result["long_cycle"] = int(size > 3)
        result["candidates"] = len(ids)
        result["other_dyads"] = sum(f.asked for f in features)
        result["possible"] = int(len(set(x + x * z)) == 3)
        result["prior_all_incoming"] = float(z.sum())
        # Artificial extra information: all reverse labels known before acting.
        # Query the two highest estimated acceptances amongst incoming positives.
        informed = design.greedy(a * z)
        result["informed.any_mutual"] = any_at_two(design.two_step(informed), x, z)
        opt, realized = bilateral.optimum(a, r, x, z)
        assert opt >= max(v[0] for v in expected.values()) - TOL
        result["either_first.model"] = opt
        result["either_first.any_mutual"] = realized
        profiles.append(result)
    if not profiles:
        raise ValueError("Empty evaluation event")
    stats = {k: sum(p[k] for p in profiles) for k in profiles[0]}
    # Exposure is hypothetical, pooling the separate leave-one-out evaluations.
    for contrast in PRIMARY:
        left, right = PAIRS[contrast]
        assert abs(sum(loads[left].values()) - sum(loads[right].values())) < TOL
        moved = sum(abs(loads[left][i] - loads[right][i]) for i in event) / 2
        stats["load_shift." + contrast] = moved
        for tag, which in (("left", left), ("right", right)):
            stats[f"peak.{contrast}.{tag}"] = len(profiles) * max(loads[which].values())
    return len(profiles), stats


def pooled(rows):
    count = sum(n for n, _ in rows)
    return {key: sum(d[key] for _, d in rows) / count for key in rows[0][1]}


def cluster_means(rows, labels):
    by = defaultdict(list)
    for row, g in zip(rows, labels, strict=True):
        by[g].append(row)
    return [pooled(by[k]) for k in sorted(by)]


def results(rows, labels):
    means = cluster_means(rows, labels)
    overall = pooled(rows)
    contrasts = {}
    for name in PAIRS:
        key = "gap." + name + ".any_mutual"
        by = np.array([d[key] for d in means])
        summary = {
            "mean": by.mean(),
            "event_person_mean": overall[key],
            "positive_clusters": int(np.sum(by > TOL)),
            "negative_clusters": int(np.sum(by < -TOL)),
            "positive_units": round(
                overall["improve." + name] * sum(n for n, _ in rows)
            ),
            "negative_units": round(
                overall["decrease." + name] * sum(n for n, _ in rows)
            ),
        }
        if len(by) > 1:
            deletion = (by.sum() - by) / (len(by) - 1)
            summary["drop_one"] = [deletion.min(), deletion.max()]
        if name in PRIMARY:
            summary["cluster_deltas"] = by.tolist()
            if len(by) > 2:
                drop2 = [
                    (by.sum() - i - j) / (len(by) - 2) for i, j in combinations(by, 2)
                ]
                summary["drop_two"] = [min(drop2), max(drop2)]
                summary["replace_two"] = [
                    min(drop2) * (len(by) - 2) / len(by) - 4 / (3 * len(by)),
                    max(drop2) * (len(by) - 2) / len(by) + 4 / (3 * len(by)),
                ]
        contrasts[name] = summary
    return {
        "events": len(rows),
        "participant_events": sum(n for n, _ in rows),
        "clusters": len(means),
        "contrasts": contrasts,
        "cluster_weighted": {
            key: np.mean([row[key] for row in means]) for key in overall
        },
        "unit_weighted": overall,
    }


def tail(k, n):
    """Exact supremum of Pr(S>=k), independent Bernoullis with sum p <= n/2."""
    from fractions import Fraction

    if k <= n / 2:
        return Fraction(1)
    best = Fraction(0)
    for ones in range(n // 2 + 1):
        for free in range(1, n - ones + 1):
            p = Fraction(n - 2 * ones, 2 * free)
            if p > 1:
                continue
            val = sum(
                comb(free, j) * p**j * (1 - p) ** (free - j)
                for j in range(k - ones, free + 1)
            )
            best = max(best, val)
    return best


def combine(sources):
    reports = list(sources.values())
    names = reports[0]["cluster_weighted"].keys()
    equal_source = {
        name: np.mean([d["cluster_weighted"][name] for d in reports]) for name in names
    }
    tests = {}
    for name in PRIMARY:
        x = np.concatenate([r["contrasts"][name]["cluster_deltas"] for r in reports])
        k = int((x > TOL).sum())
        raw = tail(k, len(x))
        tests[name] = {
            "clusters": len(x),
            "positive": k,
            "sign_p": float(raw),
            "bonferroni": min(1.0, float(2 * raw)),
            "equal_cluster_mean": x.mean(),
            "source_means_positive": all(
                r["contrasts"][name]["mean"] > TOL for r in reports
            ),
        }
    return {"equal_source": equal_source, "tests": tests}
