"""Independent audit of ranking support, indistinguishable files and evidence.

Use independent.py and verify_trades.py to reconstruct the locked policies.
The MILP proposes witnesses. Validate them using independent integer counts.
No individual rankings or per-person outputs leave memory.
"""
import argparse
import json
import math
from fractions import Fraction
from itertools import batched, combinations, permutations
from pathlib import Path

import numpy as np

import independent as alt
import verify_trades as checker

HERE = Path(__file__).resolve().parent
BITS8 = [1, 2, 4, 6, 8]
SCALE = 164
NQ = 9450
DOMAIN = np.arange(-44, 52)
LEFT, RIGHT = np.array(alt.EDGES).T
TRIPLES = np.array(list(combinations(DOMAIN, 3)), dtype=np.int64)


def scoring(policy):
    """Collapse each changed cell directly to a signed truth times a mask."""
    changed = policy["projected"] != policy["me6"]
    assert changed.sum() == 179 and changed.any(axis=2).sum() == SCALE
    assert changed.any(axis=(1, 2)).sum() == 141
    terms = []
    for b, t, c in zip(*np.where(changed), strict=True):
        target = alt.TRIPLES[b, t]
        x, y = np.delete(alt.TRIPLES[b], t)
        terms.append((x, y, target, c // 2, c % 2, policy["projected"][b, t, c]))

    def score(orders):
        pos = np.argsort(orders, axis=1)
        values = pos[:, LEFT] < pos[:, RIGHT]
        delta = np.zeros(len(orders), dtype=np.int64)
        for x, y, t, cx, cy, yes in terms:
            meet = (values[:, x] == cx) & (values[:, y] == cy)
            delta += meet * (2 * (values[:, t] == yes).astype(np.int8) - 1)
        return delta

    return score


def all_orders(score, reference):
    """Use a permutation iterator and the last representative of each score."""
    counts = {}
    examples = {}
    for batch in batched(permutations(range(10)), 16384):
        values = score(np.array(batch, dtype=np.int8))
        vals, loc, freq = np.unique(values[::-1], return_index=True, return_counts=True)
        for v, j, n in zip(vals, loc, freq, strict=True):
            examples[int(v)] = batch[-1-int(j)]
            counts[int(v)] = counts.get(int(v), 0) + int(n)
    assert sum(counts.values()) == math.factorial(10)
    assert sorted(counts) == DOMAIN.tolist() == reference["domain"]
    assert [counts[g] for g in DOMAIN] == reference["order_frequencies"]
    print("Multiplicity agreement for", len(counts), "scores over", sum(counts.values()), "orders")
    return examples


def integer_rank(rows):
    """Rational elimination by normalized integer row combinations."""
    pivots = {}
    for r in rows:
        row = list(map(int, r))
        for col in range(len(row)):
            if not row[col]:
                continue
            if col not in pivots:
                pivots[col] = row
                break
            p = pivots[col]
            row = [p[col]*x - row[col]*y for x, y in zip(row, p, strict=True)]
            d = math.gcd(*row)
            if d:
                row = [x // d for x in row]
    return len(pivots)


def check_trades(score, examples):
    """Omit two free positions and pair the consecutive positions left over."""
    patterns = []
    for a, b in combinations(range(10), 2):
        rest = [k for k in range(10) if k not in (a, b)]
        pairs = list(batched(rest, 2))
        if all(v == u + 1 for u, v in pairs):
            patterns.append(pairs)
    assert len(patterns) == 15
    rows = []
    for original in examples.values():
        group = []
        for pairs in patterns:
            for code in range(16):
                r = list(original)
                for s, (u, v) in enumerate(pairs):
                    if code >> s & 1:
                        r[u], r[v] = r[v], r[u]
                group.append(r)
        scores = score(np.array(group))
        weights = np.array([1 - 2 * (k.bit_count() % 2) for k in range(16)])
        for h in scores.reshape(-1, 16):
            delta = np.zeros(len(DOMAIN), dtype=int)
            np.add.at(delta, h - DOMAIN[0], weights)
            assert delta.sum() == 0 and delta @ DOMAIN == 0
            rows.append(delta)
    dim = integer_rank(rows)
    assert dim == len(DOMAIN) - 2
    base, extra = divmod(2000 // 8, dim)
    choices = (1 + base)**(dim - extra) * (2 + base)**extra
    partial = math.comb(2000 + dim, dim)
    print("Integer rank", dim, "from", len(rows), "balanced switches")
    print("Bits for n=2000", (choices - 1).bit_length(), (partial - 1).bit_length())
    return patterns


def fixed_price_check():
    """The minimum-stake products distinguish histograms of equal size."""
    small = {}
    for g in map(int, DOMAIN):
        num = 263723 + 200*g
        assert Fraction(num, 263912) == 1 + (200*g - 189)*Fraction(1, 8*(164*200 + 189))
        assert num % 2 and num % 5
        for d in range(2, 96):
            while num % d == 0:
                num //= d
        if num == 1:
            small[g] = 263723 + 200*g
    # The other 91 each have a prime >95 dividing none of the others.
    assert sorted(small) == [-40, -25, 4, 11, 35]
    for g, p in zip(sorted(small), (79, 89, 53, 67, 71), strict=True):
        assert all(p % i != 0 for i in range(2, p))
        assert [k for k, v in small.items() if v % p == 0] == [g]
    print("All 96 minimum-stake numerator exponents recoverable")


def synthetic(policy, score, examples, patterns):
    """Four independent adjacent swaps preserve every three-comparison table."""
    triples = np.array(list(combinations(range(45), 3)))
    specs = [(1, 5, 136, [(8, 912)]), (37, 13, 76, [(-9, 1239), (-8, 153)])]
    for start, pattern, copies, fill in specs:
        cube = [examples[start]]
        for i, j in patterns[pattern]:
            extra = []
            for order in cube:
                r = list(order)
                r[i], r[j] = r[j], r[i]
                extra.append(tuple(r))
            cube += extra
        assert len(set(cube)) == 16
        pad = sum(([examples[g]] * count for g, count in fill), [])
        observations = []
        for parity in range(2):
            core = np.array([r for k, r in enumerate(cube) if k.bit_count()%2 == parity])
            signs = alt.signs(core, alt.EDGES)
            all_joint = alt.encode(signs, triples)
            cells = np.stack([(all_joint == i).sum(axis=1) for i in range(8)])
            assert cells.shape == (8, 14190)
            orders = np.vstack([np.tile(core, (copies, 1)), pad])
            assert orders.shape == (2000, 10)
            info, gram, context, targets, hist = checker.recount(orders, policy)
            cat = check_score(f"cube {start}, parity {parity}", score(orders))
            assert cat["total"] == info["gain"]
            assert cat["buy"] == info["cautious"]
            observations.append((cat, cells, checker.by_rank(orders), gram, context, targets, hist))
        a, b = observations
        assert all(np.array_equal(x, y) for x, y in zip(a[1:], b[1:], strict=True))
        assert a[0]["total"] == b[0]["total"]
        assert a[0]["buy"] != b[0]["buy"]
        if start == 37:
            assert a[0]["squares"] == b[0]["squares"]


def count_upper(n):
    """Maximum histogram count at fixed total, via the Gaussian binomial."""
    h = [1]
    for j in range(1, len(DOMAIN)):
        # Multiply by (1 - z^(n+j))/(1 - z^j), including all coefficients.
        prev = h
        h = prev.copy() + [0] * n
        shift = n + j
        for k in range(shift, len(h)):
            h[k] -= prev[k-shift]
        for k in range(j, len(h)):
            h[k] += h[k-j]
        assert len(h) == n*j + 1 and h == h[::-1]
        assert min(h) >= 1 and sum(h) == math.comb(n+j, j)
    print("Conditional histogram upper", (max(h)-1).bit_length(),
          "peak score sum", h.index(max(h)) + n*int(DOMAIN[0]))


def evidence(sample, price=Fraction(1, 10000)):
    """Integer test with common denominator fixed across all stakes and rows."""
    a, d = price.numerator * NQ, price.denominator
    z = 8 * (SCALE * d + a)
    num = sum(math.prod(z + k * (d*int(g) - a) for g in sample) for k in BITS8)
    return Fraction(num, 5 * z**len(sample))


def moments(sample, price=Fraction(1, 10000)):
    """Enumerate feasible vertices of the three-equality nonnegative moment slice."""
    s, q, n = int(sample.sum()), int(sample @ sample), len(sample)
    a, b, c = TRIPLES.T
    weights = np.column_stack(((q-(b+c)*s+b*c*n)*(c-b),
                               -(q-(a+c)*s+a*c*n)*(c-a),
                               (q-(a+b)*s+a*b*n)*(b-a)))
    ok = (weights >= 0).all(axis=1)
    w = weights[ok]
    val = TRIPLES[ok]
    den = ((b-a)*(c-b)*(c-a))[ok]
    for degree, moment in enumerate([n, s, q]):
        assert np.array_equal((w*(val**degree)).sum(axis=1), den*moment)
    cost = float(price * NQ)
    components = []
    for b8 in BITS8:
        log_growth = np.log1p((b8/8) * (val - cost)/(SCALE + cost))
        components.append((w * log_growth).sum(axis=1) / den)
    logs = np.column_stack(components)
    # One vertex simultaneously optimizes all five growth factors.
    low, high = logs.sum(axis=1).argmin(), logs.sum(axis=1).argmax()
    assert np.allclose(logs[low], logs.min(axis=0), atol=1e-11, rtol=1e-11)
    assert np.allclose(logs[high], logs.max(axis=0), atol=1e-11, rtol=1e-11)
    return tuple(float(np.exp(logs[i]).mean()) for i in (low, high))


def check_score(name, sample, expected=None):
    assert np.isin(sample, DOMAIN).all()
    value = evidence(sample)
    lo, hi = moments(sample)
    assert lo <= float(value) * (1 + 1e-12) and hi >= float(value) * (1 - 1e-12)
    results = dict(total=int(sample.sum()), squares=int(sample@sample),
                   lower=lo, upper=hi, evidence=float(value), buy=value >= 20)
    if expected is not None:
        for key, number in results.items():
            assert math.isclose(number, expected[key], rel_tol=1e-11, abs_tol=1e-12)
    print(name, results, flush=True)
    return results


def pair(policy, read, score, recipe):
    import reliability
    import replay

    p = {k: np.where(v, 1, -1).astype(np.int8) for k, v in policy.items()}
    original = read("E")
    generated = replay.steps(checker.signed(original), p, recipe, limit=12)
    start = checker.rankings(generated.copy())
    assert checker.verify_path(original, start, recipe["moves"][:12])
    candidate, report = reliability.search(generated.copy(), p, "all", 10, 45, 1)
    end = checker.rankings(candidate)
    assert checker.verify_path(start, end, report["steps"])
    A, g1, c1, _, h1 = checker.recount(start, policy)
    B, g2, c2, _, h2 = checker.recount(end, policy)
    active = (policy["projected"] != policy["me6"]).any(axis=(1, 2))
    assert active.sum() == 141
    assert np.array_equal(h1[active], h2[active])
    assert np.array_equal(g1, g2) and np.array_equal(c1, c2)
    initial_gram, _, _ = alt.summarize(original)
    assert np.array_equal(initial_gram[np.triu_indices(45)], g1)
    for key in ("baseline", "projected", "changed_requests"):
        assert A[key] == B[key]
    assert A["baseline"] == 12671476 and A["projected"] == 12674478
    print("Shared integers", A["baseline"], A["projected"], A["changed_requests"])
    print("Same active cells", h1[active].size,
          "changed inactive blocks", int((h1[:, 7] != h2[:, 7]).sum()),
          "same marginal ranks", np.array_equal(checker.by_rank(start), checker.by_rank(end)))
    a, b = check_score("A", score(start)), check_score("B", score(end))
    assert a["total"] == b["total"] == 3002
    assert a["squares"] == 156480 and b["squares"] == 190798
    assert a["buy"] and not b["buy"]
    for actual, log in ((a, report["before"]), (b, report["after"])):
        assert math.isclose(actual["evidence"], log["statistic"], rel_tol=1e-11)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--recipe", type=Path)
    cli.add_argument("--pair-only", action="store_true")
    args = cli.parse_args()
    assert not args.pair_only or args.recipe
    read = alt.archive_reader(checker.ARCHIVE)
    policy = checker.locked(read)
    score = scoring(policy)
    reference = json.loads((HERE / "curve.json").read_text())
    if not args.pair_only:
        fixed_price_check()
        examples = all_orders(score, reference)
        patterns = check_trades(score, examples)
        synthetic(policy, score, examples, patterns)
        for role in ("G", "E"):
            check_score(role, score(read(role)), reference[role])
        count_upper(2000)
    if args.recipe:
        pair(policy, read, score, json.loads(args.recipe.read_text()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification.")
    main()
