"""Independent replay of protocol.md at 9df4f9e. Run without arguments for synthetic tests.

Use --released-archive PATH only after all four splits have been opened by the
primary study. Only aggregate results and fingerprints of policies are emitted.
"""

import argparse
import hashlib
import io
import json
import math
import zipfile
from itertools import combinations, permutations
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.special import logsumexp, softmax


def matchings(items):
    """Match the smallest remaining item, then recurse in lexicographic order."""
    if not items:
        yield ()
    for j in range(1, len(items)):
        for tail in matchings(items[1:j] + items[j + 1 :]):
            yield ((items[0], items[j]),) + tail


EDGES = list(combinations(range(10), 2))
LOCAL = list(combinations(range(6), 2))
SIXES = list(combinations(range(10), 6))
BLOCKS = np.array([[EDGES.index((s[a], s[b])) for a, b in LOCAL] for s in SIXES])
FIFTEEN = np.array([[LOCAL.index(e) for e in m] for m in matchings(tuple(range(6)))])
TRIPLES = BLOCKS[:, FIFTEEN].reshape(-1, 3)
M = len(TRIPLES)
QUERIES = 3 * M
SIZE = 315
COST = 1 / 10_000
CELLS = np.arange(8)
WEIGHTS = np.array([4, 2, 1])
HIGH = CELLS | WEIGHTS[:, None]
LOW = CELLS & ~WEIGHTS[:, None]
OBSERVED = np.stack([CELLS[(CELLS & bit) == 0] for bit in WEIGHTS])
SIGN = np.where(CELLS[:, None] & WEIGHTS, 1, -1)
TRUTH = SIGN.T > 0
I, J = np.triu_indices(3, k=1)
MOMENTS = np.column_stack([SIGN, SIGN[:, I] * SIGN[:, J]])
PARITY = SIGN.prod(axis=1)
POSITIONS = np.random.default_rng(461903).permutation(5000)
SPLITS = dict(zip("TSGE", np.split(POSITIONS, [2000, 2500, 3000]), strict=True))


def signs(order, edges):
    pos = order.argsort(axis=1)
    a, b = np.array(edges).T
    return (pos[:, a] < pos[:, b]).T.astype(np.uint8)


def encode(wins, triples):
    return 4 * wins[triples[:, 0]] + 2 * wins[triples[:, 1]] + wins[triples[:, 2]]


def summarize(order):
    wins = signs(order, EDGES)
    codes = encode(wins, TRIPLES)
    hist = np.column_stack([(codes == k).sum(axis=1) for k in CELLS])
    public = wins.astype(float)
    return public @ public.T, hist, codes


class SixItemModel:
    """Exponential family on the 720 orders, fitted by damped Newton steps."""

    def __init__(self):
        wins = signs(np.array(list(permutations(range(6)))), LOCAL)
        self.i, self.j = np.triu_indices(15)
        self.stats = (wins[self.i] * wins[self.j]).T.astype(float)
        self.uniform = self.stats.mean(axis=0)
        # Remove affine dependencies caused by transitivity. Whiten at the
        # uniform distribution to start Newton with an identity Hessian.
        u, d, vt = np.linalg.svd(self.stats - self.uniform, full_matrices=False)
        use = d > d[0] * 1e-12
        self.basis = u[:, use] * math.sqrt(720)
        self.transform = vt[use].T * (math.sqrt(720) / d[use])
        code = encode(wins, FIFTEEN)
        self.marginal = np.eye(8)[code.T].reshape(720, 15 * 8)
        assert np.all(self.marginal.sum(axis=0) == 90)

    def distribution(self, target):
        centered = self.basis - (target - self.uniform) @ self.transform
        # The linear term of the dual is absorbed in centered, so minimize
        # logsumexp(centered @ theta). Track only the 720 logits.
        logits = np.zeros(720)
        for _ in range(100):
            p = softmax(logits)
            gradient = p @ centered
            if np.max(abs(gradient)) < 2e-13:
                return p
            hessian = centered.T @ (p[:, None] * centered) - np.outer(gradient, gradient)
            step = np.linalg.solve(hessian, gradient)
            direction = centered @ step
            scale = min(1.0, 4 / np.max(abs(direction)))
            decrement = gradient @ step
            if decrement > 1e-13:
                before = logsumexp(logits)
                while logsumexp(logits - scale * direction) > before - scale * decrement / 100:
                    scale *= 0.5
                    if scale < 1e-14:
                        raise ArithmeticError("ME6 backtracking stalled")
            logits -= scale * direction
        raise ArithmeticError("ME6 failed to converge")

    def fit(self, gram, n):
        target = (gram[BLOCKS[:, self.i], BLOCKS[:, self.j]] + self.uniform) / (n + 1)
        law = np.stack([self.distribution(row) for row in target])
        residual = float(np.max(abs(law @ self.stats - target)))
        if residual >= 1e-10:
            raise ArithmeticError("ME6 public moment mismatch")
        return (law @ self.marginal).reshape(M, 8), residual


def maxent_three(base):
    # The only direction preserving all six moments is parity. At the entropy
    # maximum the products of probabilities for the two parities agree.
    plus = base[:, PARITY > 0]
    minus = base[:, PARITY < 0]
    lo = -plus.min(axis=1)
    hi = minus.min(axis=1)
    assert np.all(lo < hi)
    for _ in range(60):
        mid = (hi + lo) / 2
        up = (plus + mid[:, None]).prod(axis=1) < (minus - mid[:, None]).prod(axis=1)
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    p = base + ((hi + lo) / 2)[:, None] * PARITY
    assert np.all(p > 0)
    return p


def public_models(gram, n):
    singles = gram.diagonal()[TRIPLES]
    both = gram[TRIPLES[:, I], TRIPLES[:, J]]
    cross = n + 4 * both - 2 * (singles[:, I] + singles[:, J])
    sums = np.column_stack([2 * singles - n, cross])
    mass = sums @ MOMENTS.T
    linear = (1 + mass / n) / 8
    me3 = maxent_three((1 + mass / (n + 1)) / 8)
    error = float(np.max(abs(me3 @ MOMENTS - sums / (n + 1))))
    if error >= 1e-10:
        raise ArithmeticError("ME3 public moment mismatch")
    return linear, me3, error


def predict(law):
    # Each action appears twice, since either value of the target is possible.
    return law[:, HIGH] - law[:, LOW] > -1e-10


def accuracy(actions):
    return (actions == TRUTH).astype(np.int8)


def average(by_target, probabilities):
    return np.einsum("mts,ms->m", by_target, probabilities) / 3


def select(score):
    return np.argsort(-score.round(12), kind="stable")[:SIZE]


def choose(actions, empirical, me6, me3, linear, calibration):
    changes = accuracy(actions["full"]) - accuracy(actions["me6"])
    frequency = average(abs(changes), empirical)
    training = average(changes, empirical)
    observed = average(changes, calibration)
    design = np.column_stack([
        np.ones(M), (changes != 0).mean(axis=(1, 2)), frequency, training,
        average(changes, me6), average(changes, me3), average(changes, linear),
    ])
    coefficients, _, rank, _ = np.linalg.lstsq(design, observed, rcond=1e-10)
    forecast = design @ coefficients
    lists = {
        "frequency": select(frequency),
        "training": select(training),
        "raw": select(observed),
        "projected": select(forecast),
        "public": np.random.default_rng(461911).permutation(M)[:SIZE],
    }
    for name, ids in lists.items():
        actions[name] = actions["me6"].copy()
        actions[name][ids] = actions["full"][ids]
    return lists, forecast, int(rank), changes


def hits(actions, codes):
    per_code = accuracy(actions).sum(axis=1, dtype=np.int8)
    return np.take_along_axis(per_code, codes, axis=1).sum(axis=0)


def count_changes(a, b):
    changed = a != b
    return int(changed.sum() // 2), int(changed.any(axis=2).sum())


def gate(gain, possible, cost):
    if cost == 0 and possible == 0:
        return None
    bounds = possible / QUERIES
    scaled = (gain / QUERIES - cost) / (bounds + cost)
    factors = 1 + np.outer([0.125, 0.25, 0.5, 0.75, 1], scaled)
    assert np.all(factors >= 0)
    test = float(factors.prod(axis=1).mean())
    # The only prices in the protocol are 0 and 1/10,000.
    assert cost in (0, COST)
    buy = gain.sum() * 10_000 > QUERIES * len(gain) * round(10_000 * cost)
    return {"point": bool(buy), "cautious": test >= 20, "e_value": test}


def paired(diff, actions_a, actions_b, counts, charge=0):
    cells, possible = count_changes(actions_a, actions_b)
    signed = accuracy(actions_a) - accuracy(actions_b)
    helpful = int(((signed > 0) * counts[:, None, :]).sum())
    harmful = int(((signed < 0) * counts[:, None, :]).sum())
    assert helpful - harmful == diff.sum()
    mean = float(1000 * (diff.mean() / QUERIES - charge))
    se = float(1000 * diff.std(ddof=1) / (QUERIES * math.sqrt(len(diff))))
    if se == 0 and possible:
        radius = 1000 * possible / QUERIES * math.sqrt(2 * math.log(12 / 0.05) / len(diff))
    else:
        radius = NormalDist().inv_cdf(1 - 0.05 / 12) * se
    return {
        "mean": mean, "se": se, "interval": [mean - radius, mean + radius],
        "changed_cells": cells, "changed_targets": possible,
        "helpful_requests": helpful, "harmful_requests": harmful,
        "raw_people_up": int((diff > 0).sum()), "raw_people_down": int((diff < 0).sum()),
    }


def fingerprint(array):
    return hashlib.sha256(array.astype(np.uint8).tobytes(order="C")).hexdigest()


def replay(read, model):
    gram, t_counts, _ = summarize(read("T"))
    empirical = t_counts / 2000
    linear, me3, residual3 = public_models(gram, 2000)
    me6, residual6 = model.fit(gram, 2000)
    # Reconstruct all eight counts from the public archive and count 111.
    reconstructed = linear + (empirical[:, 7] - linear[:, 7])[:, None] * PARITY
    assert np.max(abs(reconstructed - empirical)) < 1e-13
    assert np.max(abs((me6 - me3) @ MOMENTS)) < 1e-10
    actions = {
        "full": predict(empirical),
        "me6": predict(me6),
        "me3": predict(me3),
        "linear": predict(linear),
        "winner": np.broadcast_to((gram.diagonal()[TRIPLES] >= 1000)[:, :, None], (M, 3, 8)),
    }
    s_gram, s_counts, _ = summarize(read("S"))
    lists, forecast, rank, changes = choose(actions, empirical, me6, me3, linear, s_counts / 500)
    g_gram, g_counts, g_codes = summarize(read("G"))
    difference = hits(actions["projected"], g_codes) - hits(actions["me6"], g_codes)
    _, possible = count_changes(actions["projected"], actions["me6"])
    paid = gate(difference, possible, COST)
    free = gate(difference, possible, 0)
    decision = "projected" if paid["cautious"] else "me6"
    refreshed, residual_refresh = model.fit(gram + s_gram + g_gram, 3000)
    actions["refit_me6"] = predict(refreshed)
    actions["refit_full"] = predict((t_counts + s_counts + g_counts) / 3000)

    _, e_counts, e_codes = summarize(read("E"))
    e_means = average(changes, e_counts / 2000)
    lists["hindsight"] = select(e_means)
    g_means = average(changes, g_counts / 500)
    assert abs(g_means[lists["projected"]].sum() / M - difference.mean() / QUERIES) < 1e-13
    totals = {name: hits(a, e_codes) for name, a in actions.items()}
    comparisons = {}
    for a, b, charge in [
        ("full", "me6", 0), ("me6", "me3", 0), ("projected", "me6", 0),
        ("projected", "frequency", 0), ("projected", "training", 0),
        ("cautious", "refit_me6", COST * paid["cautious"]),
    ]:
        name = decision if a == "cautious" else a
        comparisons[f"{a}-{b}"] = paired(
            totals[name] - totals[b], actions[name], actions[b], e_counts, charge,
        )
    return {
        "max_moment_errors": {"me6": residual6, "me3": residual3, "refit_me6": residual_refresh},
        "projection_rank": rank,
        "gate": {"paid": paid, "free": free, "changed_targets": possible},
        "comparison_per_1000": comparisons,
        "E_total_hits": {name: int(values.sum()) for name, values in totals.items()},
        "E_hits_per_1000": {name: float(values.mean() * 1000 / QUERIES) for name, values in totals.items()},
        "decision_sha256": {
            name: fingerprint(a[:, np.arange(3)[:, None], OBSERVED]) for name, a in actions.items()
        },
        "lists": {
            name: {
                "mask_sha256": fingerprint(np.isin(np.arange(M), ids)),
                "E_gain_per_1000": float(e_means[ids].sum() * 1000 / M),
                **({
                    "G_gain_per_1000": float(g_means[ids].sum() * 1000 / M),
                    "S_fitted_per_1000": float(forecast[ids].sum() * 1000 / M),
                } if name != "hindsight" else {}),
            }
            for name, ids in lists.items()
        },
    }


def parse_split(stream, split):
    slots = {k: i for i, k in enumerate(SPLITS[split])}
    rows = np.empty((len(slots), 10), dtype=np.uint8)
    expected = [str(i).encode() for i in range(10)]
    if stream.readline().split() != [b"10", b"1"]:
        raise ValueError("unexpected order header")
    for k in range(5000):
        line = stream.readline()
        if k not in slots:
            continue
        fields = line.split()
        if fields[:2] != [b"0", b"10"] or sorted(fields[2:]) != expected:
            raise ValueError("invalid ranking record")
        rows[slots[k]] = fields[2:]
    if stream.read().strip():
        raise ValueError("too many records")
    return rows


def archive_reader(path):
    """Replay a released archive in memory. Never extract or print a response."""
    member = "sushi3-2016/sushi3a.5000.10.order"
    digest = "4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8"
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError("unexpected archive digest")

    def read(split):
        with zipfile.ZipFile(path) as archive, archive.open(member) as stream:
            return parse_split(stream, split)

    return read


def literal_check(order):
    """Check the fast evaluator against direct conditional voting on a toy sample."""
    triples = []
    for edges in combinations(EDGES, 3):
        items = tuple(sorted({x for e in edges for x in e}))
        if len(items) == 6:
            triples.append((items, edges))
    triples.sort()
    train = order[:-1].tolist()
    test = order[-1].tolist()
    expected = 0
    for k, (_, edges) in enumerate(triples):
        assert tuple(EDGES[i] for i in TRIPLES[k]) == edges
        answers = [[row.index(a) < row.index(b) for a, b in edges] for row in train]
        query = [test.index(a) < test.index(b) for a, b in edges]
        for j in range(3):
            vote = sum(
                1 if answer[j] else -1
                for answer in answers
                if answer[:j] + answer[j + 1 :] == query[:j] + query[j + 1 :]
            )
            expected += (vote >= 0) == query[j]
    _, hist, _ = summarize(order[:-1])
    _, _, codes = summarize(order[-1:])
    assert hits(predict(hist / len(train)), codes)[0] == expected


def synthetic(model):
    assert M == len(set(map(tuple, TRIPLES))) == 3150 and QUERIES == 9450
    rng = np.random.default_rng(88237)
    exact = softmax(model.stats @ rng.normal(scale=0.2, size=120))
    assert np.max(abs(model.distribution(exact @ model.stats) - exact)) < 1e-12
    for vertices in (model.stats[[0]], model.stats[[0, -1]]):
        target = (2000 * vertices.mean(axis=0) + model.uniform) / 2001
        assert np.max(abs(model.distribution(target) @ model.stats - target)) < 1e-11
    law = softmax(MOMENTS @ rng.normal(scale=0.2, size=6))
    base = law - (law @ PARITY) * PARITY / 8
    assert np.max(abs(maxent_three(base[None, :]) - law)) < 1e-12
    assert predict(np.full((1, 8), 0.125)).all()
    assert np.array_equal(select(np.zeros(M)), np.arange(SIZE))
    assert not gate(np.zeros(500), 0, COST)["point"]
    assert not gate((np.arange(500) < 472).astype(int), 1, COST)["point"]
    assert gate((np.arange(500) < 473).astype(int), 1, COST)["point"]
    assert gate(np.full(500, 5), 5, COST)["cautious"]
    groups = rng.normal(size=(4, 10))
    utilities = groups[rng.integers(0, 4, size=5000)] + rng.normal(size=(5000, 10))
    order = (-utilities).argsort(axis=1)
    literal_check(order[:17])
    data = b"10 1\n" + b"".join(
        ("0 10 " + " ".join(map(str, row)) + "\n").encode() for row in order
    )

    def read(split):
        rows = parse_split(io.BytesIO(data), split)
        assert np.array_equal(rows, order[SPLITS[split]])
        return rows

    result = replay(read, model)
    for name, record in result["lists"].items():
        gain = record["E_gain_per_1000"]
        assert gain <= result["lists"]["hindsight"]["E_gain_per_1000"] + 1e-12
        if name != "hindsight":
            measured = result["E_hits_per_1000"][name] - result["E_hits_per_1000"]["me6"]
            assert abs(measured - gain) < 1e-12
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--released-archive", type=Path)
    args = parser.parse_args()
    model = SixItemModel()
    if args.released_archive is None:
        result = {"synthetic": synthetic(model)}
    else:
        result = {"released": replay(archive_reader(args.released_archive), model)}
    print(json.dumps(result, indent=2, allow_nan=False))
