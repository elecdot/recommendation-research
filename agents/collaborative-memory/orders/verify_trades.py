"""Rebuild the locked policies and recount a post-evaluation integer witness.

Only trades.transform supplies a candidate. No fitted policy file is required.
The verifier keeps both ranking multisets and all per-ranking scores in RAM.
"""

import argparse
import json
import math
from pathlib import Path

import numpy as np

import independent as alt
import trades

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[2] / "artifacts/collaborative-memory/orders/sushi3-2016.zip"
LEFT, RIGHT = np.array(alt.EDGES).T
UPPER = np.triu_indices(45)
POLICIES = ("me6", "projected")
N = 2000
PRICE_HITS = N * alt.QUERIES // 10_000


def locked(read):
    gram, counts, _ = alt.summarize(read("T"))
    _, calibration, _ = alt.summarize(read("S"))
    me6, _ = alt.SixItemModel().fit(gram, N)
    zero, me3, _ = alt.public_models(gram, N)
    a = dict(full=alt.predict(counts / N), me6=alt.predict(me6))
    lists, _, _, _ = alt.choose(a, counts / N, me6, me3, zero, calibration / 500)
    selected = json.loads((HERE / "select.json").read_text())
    gate = json.loads((HERE / "gate.json").read_text())
    mask = np.isin(np.arange(alt.M), lists["projected"])
    assert alt.fingerprint(mask) == selected["lists"]["projected"]["mask_digest"]
    policy = {}
    for key in POLICIES:
        policy[key] = a[key][:, np.arange(3)[:, None], alt.OBSERVED].copy()
        assert alt.fingerprint(policy[key]) == selected["digests"][key] == gate["digests"][key]
    return policy


def signed(order):
    return 2 * alt.signs(order, alt.EDGES).T.astype(np.int64) - 1


def rankings(x):
    """A strict order has one item at every possible number of defeats."""
    assert x.shape == (N, 45) and np.isin(x, [-1, 1]).all()
    beats = np.zeros((N, 10, 10), dtype=bool)
    beats[:, LEFT, RIGHT] = x > 0
    beats[:, RIGHT, LEFT] = x < 0
    losses = beats.sum(axis=1)
    assert np.all(np.sort(losses, axis=1) == np.arange(10))
    order = np.argsort(losses, axis=1)
    assert np.array_equal(signed(order), x)
    return order


def by_rank(order):
    return np.stack([np.bincount(column, minlength=10) for column in order.T])


def recount(order, policy):
    """Integer counts from legal orders, preserving duplicate multiplicities."""
    unique, copies = np.unique(order, axis=0, return_counts=True)
    assert copies.min() > 0 and copies.sum() == N
    place = unique.argsort(axis=1)
    wins = (place[:, LEFT] < place[:, RIGHT]).T.astype(np.int64)
    gram = (wins * copies) @ wins.T
    code = alt.encode(wins.astype(np.uint8), alt.TRIPLES)
    histogram = np.column_stack([(code == k) @ copies for k in alt.CELLS])
    assert np.all(histogram.sum(axis=1) == N)
    negative = histogram[:, alt.OBSERVED]
    positive = histogram[:, alt.OBSERVED | alt.WEIGHTS[:, None]]
    contexts = positive + negative
    assert contexts.shape == (3150, 3, 4) and contexts.sum() == N * alt.QUERIES
    cells = {k: np.where(policy[k], positive, negative) for k in POLICIES}
    by_target = np.zeros(45, dtype=np.int64)
    np.add.at(by_target, alt.TRIPLES, cells["me6"].sum(axis=2))
    base = int(by_target.sum())
    proposed = int(cells["projected"].sum())
    gain = proposed - base

    # Independently recompute the product statistic on multiplicity-weighted
    # identical rankings. No hypothetical evaluation statistic is a G decision.
    changed = policy["projected"] != policy["me6"]
    u = int(changed.any(axis=2).sum())
    delta = np.zeros(len(unique), dtype=np.int64)
    for b, t in zip(*np.where(changed.any(axis=2)), strict=True):
        c = code[b]
        lookup = np.searchsorted(alt.OBSERVED[t], c & (7 ^ int(alt.WEIGHTS[t])))
        truth = (c & int(alt.WEIGHTS[t])) != 0
        for sign, key in ((1, "projected"), (-1, "me6")):
            delta += sign * (policy[key][b, t, lookup] == truth)
    assert delta @ copies == gain and np.max(abs(delta)) <= u
    ratio = (delta - alt.COST * alt.QUERIES) / (u + alt.COST * alt.QUERIES)
    with np.errstate(divide="ignore"):
        logs = np.log1p(np.outer([.125, .25, .5, .75, 1.], ratio)) @ copies
    statistic = float(np.exp(logs).mean())
    summary = dict(
        rows=N, distinct=len(unique), baseline=base, projected=proposed,
        changed_requests=int(contexts[changed].sum()), gain=gain,
        gain_1k=1000 * gain / (N * alt.QUERIES),
        point=gain > PRICE_HITS, cautious=statistic >= 20, statistic=statistic,
    )
    return summary, gram[UPPER], contexts, by_target, histogram


def verify_path(before, after, moves):
    """For distinct moved edges the endpoints determine each step's rows."""
    if len({m["edge"] for m in moves}) != len(moves):
        return False  # Repeated edges can cancel. Still check both endpoints.
    pos = before.argsort(axis=1)
    final = after.argsort(axis=1)
    for move in moves:
        e = move["edge"]
        i, j = alt.EDGES[e]
        take = (pos[:, i] < pos[:, j]) != (final[:, i] < final[:, j])
        assert take.sum() == move["swaps"]
        assert np.all(abs(pos[take, i] - pos[take, j]) == 1)
        bits = (pos[take][:, LEFT] < pos[take][:, RIGHT]).astype(np.int64)
        flip = 1 - 2 * bits[:, e]
        assert flip.sum() == 0 and np.all((flip @ bits)[np.arange(45) != e] == 0)
        pos[take, i], pos[take, j] = pos[take, j], pos[take, i]
    assert np.array_equal(pos, final)
    return True


def verify(options):
    read = alt.archive_reader(ARCHIVE)
    policy = locked(read)
    original = read("E")
    x = signed(original)
    assert np.array_equal(rankings(x), original)
    # Give the optimizer private copies. It cannot modify the reference inputs.
    rules = {key: np.where(value, 1, -1).astype(np.int8) for key, value in policy.items()}
    y, log = trades.transform(x.copy(), rules, **options, verbose=False)
    altered = rankings(y)
    start, g0, c0, targets0, h0 = recount(original, policy)
    end, g1, c1, targets1, h1 = recount(altered, policy)
    measured = json.loads((HERE / "test.json").read_text())["comparison_to_old_me6"]
    assert start["baseline"] == measured["me6"]["hits"] == 12671476
    assert start["projected"] == measured["projected"]["hits"] == 12670876
    assert start["gain"] == -600 and PRICE_HITS == 1890
    assert len(g0) == 1035 and np.array_equal(g0, g1)
    assert np.array_equal(c0, c1)
    same_score = end["baseline"] == start["baseline"]
    same_targets = np.array_equal(targets0, targets1)
    same_ranks = np.array_equal(by_rank(altered), by_rank(original))
    mode = options["mode"]
    if "score" in mode or "target" in mode:
        assert same_score
    if "target" in mode:
        assert same_targets
    if "position" in mode:
        assert same_ranks
    if "absent" in mode:
        # The mixed difference over the four possible contexts detects when
        # the total ME6 hit count can depend on the missing interaction.
        contrast = np.array([1, -1, -1, 1])
        relevant = (policy["me6"].astype(int) @ contrast).sum(axis=1) != 0
        assert np.array_equal(h0[relevant, 7], h1[relevant, 7])
    for name, actual in (("initial", start), ("final", end)):
        for key, value in log[name].items():
            assert math.isclose(actual[key], value, rel_tol=1e-10, abs_tol=1e-12)
    diff = end["gain"] - start["gain"]
    assert diff == sum(move["gain"] for move in log["moves"])
    assert diff * options["direction"] >= 0
    assert int(np.any(x != y, axis=1).sum()) == log["changed_people"]
    assert int((x != y).sum()) == log["changed_pairs"]
    assert not diff or not np.array_equal(h0, h1)
    return dict(
        **options, original=start, constructed=end, price_hits=PRICE_HITS,
        crossed_price=start["gain"] <= PRICE_HITS < end["gain"],
        equal_gram_counts=len(g0), equal_context_counts=c0.size,
        equal_me6_total=same_score, equal_me6_by_target=same_targets,
        equal_position_counts=same_ranks, changed_111_counts=int((h1[:, 7] != h0[:, 7]).sum()),
        steps=len(log["moves"]), swaps=sum(move["swaps"] for move in log["moves"]),
        stepwise_adjacency_and_gram_verified=verify_path(original, altered, log["moves"]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled for verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", default="direct-score")
    parser.add_argument("--nodes", type=int, default=32)
    parser.add_argument("--trials", type=int, default=45)
    parser.add_argument("--direction", type=int, choices=(1, -1), default=1)
    args = parser.parse_args()
    print(json.dumps(verify(vars(args)), indent=2, allow_nan=False))
