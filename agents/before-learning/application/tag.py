"""Post hoc contrast decomposition with a candidate's prior approval rate.

Only source summaries leave this program. No new policy is fitted.
"""

import io
import json
from contextlib import redirect_stdout
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np

import design
import exact
import referee

HERE = Path(__file__).resolve().parent
KEYS = ("discovery", "replacement")
READOUT = ("observed", "tag", "residual", "ex_ante", "tag_tv")
SIGNS = ("same_nonzero_sign", "opposite_sign", "observed_only", "tag_only")
TOL = 1e-9
SEED = 2026122501
DRAWS = 32


@lru_cache(maxsize=256)
def compile_rules(features):
    """Both frozen optimizers use rational masses before evaluation."""
    pair = design.oriented_pair(features, design.feature_cycle(features))
    base, alt = exact.policies(features, "product")
    a, b = design.rates(features)
    return a, b, (pair, (alt, base))


def contrasts(features, x, z):
    a, b, rules = compile_rules(features)
    y = x * z
    labels = np.stack((1 - x, x))
    for left, right in rules:
        d = left - right
        path = d[x, np.arange(len(x))]
        q = path.sum(axis=0)
        assert np.max(abs(d + d.transpose(0, 2, 1))) < TOL
        assert np.max(abs(d.sum(axis=2))) < TOL
        assert np.max(abs(labels @ path @ labels.T)) < TOL
        observed = float(np.sum(path * np.maximum.outer(y, y)))
        score = float(q @ (x * b))
        residual = float(q @ (x * (z - b)))
        joint_one = labels @ (path * b) @ labels.T
        # For each report word, the change for U=0 is minus that for U=1.
        tv = float(np.sum(abs(joint_one)))
        assert abs(joint_one[:, 1].sum() - score) < TOL
        assert abs(score) <= tv + TOL and tv <= 1 + TOL
        assert abs(observed - score - residual) < TOL
        model = float(a @ (d[1] - d[0]) @ (a * b))
        assert (
            abs(
                model - (design.payoffs(left, a, b)[0] - design.payoffs(right, a, b)[0])
            )
            < TOL
        )
        s, t = (int(np.sign(v)) if abs(v) > TOL else 0 for v in (observed, score))
        yield (
            observed,
            score,
            residual,
            model,
            tv,
            s * t == 1,
            s * t == -1,
            s != 0 and t == 0,
            s == 0 and t != 0,
        )


def synthetic():
    # Integrate all 64 outcome pairs under the independent working model.
    f = tuple(design.Features(4, a, b) for a, b in ((1, 1), (3, 2), (0, 4)))
    a, b, _ = compile_rules(f)
    average = np.zeros((2, len(READOUT)))
    for bits in product((0, 1), repeat=6):
        x, z = np.array(bits).reshape(2, 3)
        p = np.prod(np.where(x, a, 1 - a)) * np.prod(np.where(z, b, 1 - b))
        average += p * np.array(list(contrasts(f, x, z)))[:, : len(READOUT)]
    assert np.all(average[:, 0] > 0)
    assert abs(average[:, 0] - average[:, 3]).max() < 1e-12
    assert abs(average[:, 2]).max() < 1e-12


def input_tables():
    # Preserve referee.py's group and event orders for the random replay.
    with redirect_stdout(io.StringIO()):
        groups, _, raw, _ = referee.columbia()
        archive = {
            "mixmosa": referee.mixmosa(),
            "columbia": (groups, raw),
            "northwestern": referee.northwestern(),
        }
    for groups, data in archive.values():
        for group in groups:
            for g in group:
                event = data[g]
                index = {u: {} for u, _ in event}
                for (u, v), x in event.items():
                    index[u][v] = (x, event[v, u])
                assert min(map(len, index.values())) >= 2
                data[g] = index
    return archive


def batches(event, rng):
    if rng is None:
        yield None, sorted(event)
        return
    # Discover both classes from the same root as the independent audit.
    side = {min(event): 0}
    active = list(side)
    while active:
        u = active.pop()
        for v in event[u]:
            if v not in side:
                side[v] = 1 - side[u]
                active.append(v)
            assert side[u] != side[v]
    assert len(side) == len(event)
    for k in (0, 1):
        ordered = rng.permutation(sorted(u for u, b in side.items() if b == k)).tolist()
        mid = len(ordered) // 2
        yield set(ordered[:mid]), ordered[mid:]
        yield set(ordered[mid:]), ordered[:mid]


def group_score(group, data, rng):
    values = []
    for g in group:
        event = data[g]
        for panel, test in batches(event, rng):
            for u in test:
                assert panel is None or u not in panel
                f, ids = design.problem(event, u, panel=panel)
                compile_rules(f)
                x, z = np.array([event[u][i] for i in ids]).T
                values.append(list(contrasts(f, x, z)))
    assert len(values) == sum(len(data[g]) for g in group)
    v = np.array(values)
    return v.mean(axis=0), v[:, :, len(READOUT) :].sum(axis=0).astype(int)


def format_pair(vals):
    return {
        key: {k: round(float(v), 10) for k, v in zip(READOUT, row, strict=True)}
        for key, row in zip(KEYS, vals[:, : len(READOUT)], strict=True)
    }


def cross_check(group, data):
    """Alternative optimizers, then integrate the ANY-hit surrogate directly."""
    scores = []
    for g in group:
        event = {(u, v): x for u, row in data[g].items() for v, (x, _) in row.items()}
        for u in sorted(data[g]):
            partners, f = referee.problem(event, u)
            rules, b, _ = referee.choose(f, verify=False)
            x = np.array([event[u, v] for v in partners])
            z = np.array([event[v, u] for v in partners])
            # Given independent reverse replies of mean b, either approval suffices.
            # Use b here in place of the actual z, leaving every observed x intact.
            path = {k: np.where(x[:, None], yes, no) for k, (no, yes) in rules.items()}
            scores.append(
                [
                    [
                        np.sum(
                            (path[l] - path[r]) * (1 - np.outer(1 - x * y, 1 - x * y))
                        )
                        for y in (z, b)
                    ]
                    for l, r in (referee.PRIMARY[k] for k in KEYS)
                ]
            )
    return np.mean(scores, axis=0)


def main():
    synthetic()
    archive = input_tables()
    target = json.loads((HERE / "reserved.json").read_text())
    estimates, complete = [], {}
    for name, (groups, data) in archive.items():
        means, signs = zip(
            *(group_score(group, data, None) for group in groups), strict=True
        )
        means = np.array(means)
        check = np.array([cross_check(group, data) for group in groups])
        assert np.max(abs(means[:, :, :2] - check)) < TOL
        estimates.append(means.mean(axis=0))
        complete[name] = format_pair(estimates[-1])
        for j, key in enumerate(KEYS):
            prior = target[name]["contrasts"][key]
            assert np.max(abs(means[:, j, 0] - prior["cluster_deltas"])) < TOL
            counts = np.sum(signs, axis=0)[j]
            assert sum(counts[:3]) == prior["positive_units"] + prior["negative_units"]
            complete[name][key]["units"] = dict(
                zip(SIGNS, counts.tolist(), strict=True)
            )
            complete[name][key]["groups_positive"] = dict(
                zip(
                    READOUT,
                    np.sum(means[:, j, : len(READOUT)] > TOL, axis=0).tolist(),
                    strict=True,
                )
            )
    complete["equal_sources"] = format_pair(np.mean(estimates, axis=0))
    rng = np.random.default_rng(SEED)
    draws = np.array(
        [
            [
                np.mean([group_score(g, data, rng)[0] for g in groups], axis=0)
                for groups, data in archive.values()
            ]
            for _ in range(DRAWS)
        ]
    )
    panels = {}
    expected_pp = [(3.755, 0.441), (6.746, 1.288), (8.853, 1.158), (6.451, 0.962)]
    samples = [*draws.transpose(1, 0, 2, 3), draws.mean(axis=1)]
    for name, sample, pp in zip(
        [*archive, "equal_sources"], samples, expected_pp, strict=True
    ):
        estimate = sample.mean(axis=0)
        assert np.max(abs(100 * estimate[:, 0] - pp)) < 0.00051
        panels[name] = {
            "mean": format_pair(estimate),
            "mc_se": format_pair(sample.std(axis=0, ddof=1) / np.sqrt(DRAWS)),
        }
    print(
        json.dumps(
            {"full": complete, "panel": panels, "seed": SEED, "partitions": DRAWS},
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
