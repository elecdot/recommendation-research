"""Exact checks for pivot-review.md. No corpus or evaluation split is read."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import isclose, log, prod, sqrt
from pathlib import Path
from unittest.mock import patch

from archive import Design, inspect
import decision_demo as demo


def extrapolate(nodes, values):
    return sum(values[j] * prod(Q(1 - i, j - i) for i in nodes if i != j) for j in nodes)


def pivot_checks():
    # Integer masses on four signs, with nonzero means and heterogeneous interactions.
    atoms = list(product((-1, 1), repeat=4))
    weights = (Q(1, 3), Q(2, 3))
    mu = (Q(1, 16), Q(-1, 8), Q(3, 16), Q(1, 8))
    for fixed in (True, False):
        raw, centered = Counter(), Counter()
        auxiliary = Counter()
        for t, w in zip((-1, 1), weights, strict=True):
            masses = [32 + 2*x - 4*y + 6*z + 4*u + 3*x*y + t*(5*x*y*z*u + z*u)
                      + (0 if fixed else t*(x + y - z + u)) for x, y, z, u in atoms]
            assert min(masses) > 0 and sum(masses) == 512
            dist = {(0, 0, 0, 0): 1}
            for j in range(1, 8):
                new = defaultdict(int)
                for s, count in dist.items():
                    for row, m in zip(atoms, masses, strict=True):
                        new[tuple(x+y for x, y in zip(s, row, strict=True))] += count*m
                dist = new
                if j in (1, 2, 3, 5, 7):
                    raw[j] += w * Q(sum(v*prod(s) for s, v in dist.items()), j * 512**j)
                    if fixed:
                        centered[j] += w * sum(
                            v*prod(x-j*a for x, a in zip(s, mu, strict=True))
                            for s, v in dist.items()
                        ) / (j * 512**j)
                if j == 3:
                    for i in range(4):
                        auxiliary[i] += w * Q(sum(v*s[i] for s, v in dist.items()), j * 512**j)
                    auxiliary[4] += w * Q(sum(v*s[0]*s[1] for s, v in dist.items()), j*j * 512**j)
        assert extrapolate((2, 3, 5, 7), raw) == raw[1]
        if fixed:
            assert tuple(auxiliary[i] for i in range(4)) == mu
            assert extrapolate((3, 7), centered) == centered[1]
            # A single shared auxiliary would distort the centered pair.
            assert auxiliary[4] - mu[0]*mu[1] == Q(13, 384)
        else:
            assert extrapolate((3, 7), raw) != raw[1]
    print("Count extrapolation passed. Shared auxiliary covariance:", Q(13, 384))


def graph_checks():
    # An edge is an eight-bit mask. XOR gives the odd-degree vertex set.
    edges = [2**i + 2**j for i, j in combinations(range(8), 2)]
    full = 255
    rows = defaultdict(list)
    for k in range(2, 6):
        for graph in combinations(edges, k):
            boundary = 0
            for edge in graph:
                boundary ^= edge
            if boundary.bit_count() == 2*k or (k == 5 and boundary == full):
                rows[boundary, k].append(graph)
    assert len(rows[full, 4]) == 105 and len(rows[full, 5]) == 840

    # Build Lambda_b symbolically. Its coefficients are polynomials in all b_e.
    terms = [(full, 4, (), Q(7, 4)), (full, 5, (), Q(-3, 4))]
    for edge in edges:
        terms.append((full ^ edge, 3, (edge,), Q(-1, 28)))
        for other in edges:
            if not edge & other:
                terms.append((full ^ edge ^ other, 2, (edge, other), Q(1, 140)))
    linear, quadratic = Counter(), Counter()
    for target, k, variables, scale in terms:
        graphs = rows[target, k]
        for graph in graphs:
            split_count = 0
            for coloring in range(2**k):
                a = 0
                for i, edge in enumerate(graph):
                    if coloring & (1 << i):
                        a ^= edge
                c = target ^ a
                if a.bit_count() < 4:
                    continue
                if c.bit_count() >= 4:
                    quadratic[a, c, tuple(sorted(variables))] += scale / len(graphs)
                    split_count += a.bit_count() == c.bit_count() == 4
                else:
                    powers = variables + ((c,) if c else ())
                    linear[a, tuple(sorted(powers))] += scale / len(graphs)
            if target == full:
                assert split_count == (6 if k == 4 else 14)
    assert {key: v for key, v in linear.items() if v} == {(full, ()): 1}
    assert not any(quadratic.values())
    print("Symbolic seven-sign functional passed for arbitrary b. Matching/star rows:",
          len(rows[full, 4]), len(rows[full, 5]))


def partitions(labels):
    """One tuple per partition of positions. XOR within blocks multiplies signs."""
    if not labels:
        yield ()
        return
    first, *rest = labels
    for blocks in partitions(rest):
        yield (first, *blocks)
        for i, block in enumerate(blocks):
            yield blocks[:i] + (block ^ first,) + blocks[i+1:]


def moment(stat, n):
    # Independent row-collision expansion, without generating functions.
    means = {0: Q(1), 4: Q(21, 50), 5: Q(2, 25)}
    result = Counter()
    for term, coefficient in stat:
        for blocks in partitions(term):
            poly = {(): coefficient * prod(n-i for i in range(len(blocks)))}
            for block in blocks:
                new = Counter()
                for ids, c in poly.items():
                    new[ids] += c * means.get(block, 0)
                    if block:
                        new[tuple(sorted(ids + (block,)))] += c
                poly = new
            result.update(poly)
    return result


def demo_checks():
    labels = (1, 2, 4, 3, 5, 6, 7)
    n, markets = 128, 4096
    tables = demo.sample_tables(3126578)
    assert tables.shape == (markets, 6)
    with Path(__file__).with_name("decisions.csv").open() as stream:
        issued = {(r["mode"], int(r["x"]), int(r["y"])): r for r in csv.DictReader(stream)}
    assert len(issued) == 12
    stats = {
        "wide": [],
        "narrow": [((4, 3), Q(1, n)), ((3,), Q(-21, 50))],
        "one_fixed": [((1, 6), Q(1, n))],
    }
    for mode, stat in stats.items():
        spec = Design.read(demo.configuration(demo.MODES[mode]))
        widths = dict(zip(labels, spec.widths, strict=True))

        def envelope(poly):
            return sum((abs(v)*prod(widths[i] for i in key) for key, v in poly.items()), Q(0))

        bias = moment(stat, n)
        bias[(7,)] -= 1
        b = envelope(bias)
        v = envelope(moment([(s+t, a*c) for s, a in stat for t, c in stat], n))
        report = inspect(spec, demo.summarize(tables), alpha=Q(1, 40))
        assert b == Q(report["uniform_bias_bound"]) and v == Q(report["one_table_variance_bound"])
        radius = float(b) + sqrt(40 * v / markets)
        assert isclose(float(Q(report["mean_absolute_error_bound"])),
                       float(b) + sqrt(v / markets), rel_tol=0, abs_tol=1e-12)
        estimate = sum(
            c * int(tables[:, [labels.index(i) for i in term]].prod(axis=1).sum())
            for term, c in stat
        ) / Q(markets)
        assert estimate == Q(report["estimate"])
        # The prior and released tables are fixed. Neither scoring nor generation is available.
        with patch.multiple(demo, MEAN=None, THETA=None, truth=None, sample_tables=None):
            choices = list(demo.rules(spec, tables, Q(1, 10)))
        visible = {j: Q(int(tables[:, i].sum()), n*markets) for i, j in enumerate(labels[:6])}
        # On this path all nonfixed empirical coordinates are inside the supplied box.
        lower, upper = {}, {}
        for j, mean in visible.items():
            center = {4: Q(21, 50), 5: Q(2, 25)}.get(j, Q(0))
            h = widths[j]
            if h:
                assert abs(mean-center) < h
            d = sqrt(2*(1/n + float(h)**2)*log(480)/markets)
            lower[j], upper[j] = max(center-h, mean-d), min(center+h, mean+d)
        for item in choices:
            x, y = item["x"], item["y"]
            row = issued[mode, x, y]
            truth = Q(3, 20) + x*y*Q(21, 50) + y*Q(2, 25)
            assert float(truth) == float(row["truth"])
            possible = []
            for a, c, d, e, g, h in product(*[(lower[j], upper[j]) for j in labels[:6]]):
                for t in (float(estimate)-radius, float(estimate)+radius):
                    possible.append((t+x*y*d+y*g+x*h)/(1+x*a+y*c+x*y*e))
            lo, hi = max(-1., min(possible)), min(1., max(possible))
            assert max(abs(lo-item["lower"]), abs(hi-item["upper"])) < 2e-12
            assert max(abs(lo-float(row["lower"])), abs(hi-float(row["upper"]))) < 1e-10
            decision = "buy" if lo > .1 else "skip" if hi < .1 else "unresolved"
            assert decision == row["offer"] == item["offer"]
        print(mode, "bias", b, "second moment bound", v, "estimate", estimate,
              "resolved", sum(i["offer"] != "unresolved" for i in choices))


if __name__ == "__main__":
    pivot_checks()
    graph_checks()
    demo_checks()
