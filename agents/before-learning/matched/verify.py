"""Cross-check onset results against an independent full policy-tree program."""

import json
from itertools import permutations, product

import numpy as np

from flow import (
    best_replacement,
    dual_value,
    max_pair,
    objective,
    prism,
    realize_pair,
    spaces,
    table_budget,
)
from tree_lp import PolicyTree


def close(*values):
    if not np.allclose(values, values[0], rtol=0, atol=1e-8):
        raise AssertionError(values)


def tests_on_pool(n, m, rng, full_pair, reps):
    s = spaces(n, m)
    tree = PolicyTree(n, m, m)
    summary = {
        "items": n,
        "levels": m,
        "variables": int(tree.size),
        "rows": tree.projection.shape[0],
    }
    examples = [(np.arange(n)[None, :] % m, (np.arange(n)[None, :] >= m).astype(float))]
    for h in range(reps):
        size = (1, 7, 16)[h % 3]
        x = rng.integers(m, size=(size, n))
        if size == 1:
            x[0, :m] = rng.permutation(m)
        y = rng.random((size, n))
        examples.append((x, y))
    anchored = positive = unconstrained = 0
    for h, (x, y) in enumerate(examples):
        cost = tree.score(x, y)
        w = objective(s, x, y)
        val, c = max_pair(s, w)
        a, b = map(tree.from_leaf, realize_pair(s, c))
        tree.validate(a, b)
        close(val, dual_value(s, w), cost @ (a - b))
        if full_pair or (h == 0 and n == 6 and m == 3):
            close(val, tree.best(cost))
            unconstrained += 1
        if h == 0:
            summary["extreme"] = round(float(val), 9)
        if x.shape[0] == 1:
            pr = prism(s, x[0], y[0])
            u, v = map(tree.from_leaf, realize_pair(s, pr))
            tree.validate(u, v)
            close(val, table_budget(x[0], y[0], m), pr @ w, cost @ (u - v))
        if full_pair:
            for density in (1.0, 0.48):
                base = tree.sample_policy(rng, density)
                improve, leaf = best_replacement(s, w, tree.leaf(base))
                candidate = tree.from_leaf(leaf)
                tree.validate(candidate, base)
                close(improve, (candidate - base) @ cost, tree.best(cost, base))
                anchored += 1
                positive += int(improve > 1e-8)
            uniform = tree.from_leaf(np.ones(tree.shape) / tree.shape[1])
            improve, leaf = best_replacement(s, w, tree.leaf(uniform))
            tree.validate(tree.from_leaf(leaf), uniform)
            close(improve, tree.best(cost, uniform))
            anchored += 1
            positive += int(improve > 1e-8)
        for step in range(1, m):
            if h == 0 and full_pair:
                close(0.0, tree.best(tree.score(x, y, step)))
    summary.update(
        examples=len(examples),
        direct_pair=unconstrained,
        direct_baseline=anchored,
        strictly_better=positive,
    )
    return summary


def permutation_checks():
    """All binary target tables up to symmetry, enumerated as class counts."""
    total = 0
    from itertools import combinations_with_replacement

    for m, max_n in ((2, 6), (3, 6), (4, 6)):
        for n in range(m, max_n + 1):
            s = spaces(n, m)
            cases = set()
            for data in combinations_with_replacement(range(2 * m), n):
                counts = np.bincount(data, minlength=2 * m).reshape(m, 2)
                key = tuple(sorted(tuple(row) for row in counts))
                if key in cases:
                    continue
                cases.add(key)
                x = np.array(data) // 2
                y = np.array(data) % 2
                w = objective(s, x, y)
                p = prism(s, x, y)
                close(0, np.linalg.norm(s.boundary @ p))
                assert np.abs(p).sum() <= 2 + 1e-8
                close(p @ w, table_budget(x, y, m), max_pair(s, w)[0])
                total += 1
    return total


def supports():
    """For each nonempty graph support on three items, test all policy directions."""
    s = spaces(3, 2)
    cycle, zero = 0, 0
    for enabled in product((0, 1), repeat=len(s.paths)):
        if not any(enabled):
            continue
        arcs = {ij for ij, u in zip(s.paths, enabled) if u}
        directed = any(
            {(i, j), (j, k), (k, i)} <= arcs for i, j, k in permutations(range(3))
        )
        probabilities = np.array(enabled) / sum(enabled)
        a = np.vstack([probabilities] * 2)
        gain, _ = best_replacement(s, np.ones(len(s.faces)), a)
        assert (gain > 1e-8) == directed
        cycle += directed
        zero += not directed
    # A 2-cycle by itself cannot carry a nonzero antisymmetric circulation.
    return {"useful": cycle, "rigid": zero}


def suffix_case():
    """A prefix change can be incompatible with a frozen continuation."""
    n, m = 4, 2
    x = np.array([[1, 0, 0, 1]])
    y = np.array([[0, 1, 0, 0]])
    scores = []
    for h in (2, 3, 4):
        tree = PolicyTree(n, m, h)
        leaf = np.zeros(tree.shape)
        orders = [(0, 1, 2, 3), (1, 2, 3, 0), (2, 0, 1, 3)]
        ids = list(permutations(range(n), h))
        for order in orders:
            leaf[:, ids.index(order[:h])] = 1 / 3
        base = tree.from_leaf(leaf)
        cost = tree.score(x, y, 2)
        span = tree.best(cost, base) + tree.best(-cost, base)
        scores.append(round(float(span), 9))
    close(scores[0], 2 / 3)
    close(scores[1], 0, scores[2])
    return scores


def mutual_checks(rng):
    """If mutual yes implies a yes, any-success has the second-slot contrast."""
    n = 4
    s = spaces(n, 2)
    tree = PolicyTree(n, 2, 2)
    cards = np.array(list(product((0, 1, 2), repeat=n)))
    x = (cards > 0).astype(int)
    y = (cards == 2).astype(int)
    for _ in range(5):
        base = tree.sample_policy(rng)
        _, alt = best_replacement(s, rng.normal(size=len(s.faces)), tree.leaf(base))
        a = tree.from_leaf(alt)
        tree.validate(a, base)
        for u, v in zip(x, y, strict=True):
            last = tree.score([u], [v])
            both = tree.score([u], [v], any_success=True)
            close((last - both) @ (a - base), 0)
    return 5 * len(x)


def main():
    seed = 25122026
    rng = np.random.default_rng(seed)
    tests = [
        (2, 2, True, 3),
        (3, 2, True, 10),
        (4, 2, True, 15),
        (6, 2, True, 5),
        (3, 3, True, 3),
        (4, 3, True, 4),
        (5, 3, True, 4),
        (6, 3, False, 3),
        (5, 4, False, 2),
    ]
    pools = [tests_on_pool(n, m, rng, comp, r) for n, m, comp, r in tests]
    out = {
        "seed": seed,
        "tolerance": 1e-8,
        "pools": pools,
        "binary_orbits": permutation_checks(),
        "directed_supports": supports(),
        "suffix_width": suffix_case(),
        "mutual": mutual_checks(rng),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
