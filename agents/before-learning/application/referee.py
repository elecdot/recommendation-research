"""Independent post-unsealing audit of two primary policies. Only aggregate output."""

import argparse
import csv
import hashlib
import heapq
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, pairwise
from math import comb, lcm
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[2] / "artifacts/before-learning/application"
TOL = 1e-9
HASHES = {
    "attendance": "52351cb30d4a5d69356507ad2aa9876d97263716a6f9e1e72e17d3eda6832978",
    "swiping": "10e139764f978a3ca595b7e0721276a2d8dc07f2b5b2533c128e495d6b1a7aa8",
    "mixmosa": "2b07987b0926a7aa3b5d82298d7eb7345fb34cf61713d7435012b5f85a302808",
    "columbia": "fda9a924b18880fabe6c7a71961cff20aa3c7cc2a5aa8d6e823c2fc41893814c",
    "Eastwick2007short": "41f3f5a49318d9848b5bf901313a2f93a3a1b122fa4643a253bfea609ba070e1",
}


def records(source):
    path = DATA / f"{source}.csv"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == HASHES[source]
    with path.open(encoding="latin1", newline="") as handle:
        yield from csv.DictReader(handle, strict=True)


def mixmosa():
    attendance = defaultdict(set)
    for r in records("attendance"):
        attendance[r["event_id"]].add(r["user_id"])
    events = sorted(attendance)
    overlap = np.array(
        [[bool(a & b) for a in attendance.values()] for b in attendance.values()]
    )
    count, labels = connected_components(overlap, directed=False)
    group = dict(zip(attendance, labels, strict=True))
    parts = [sorted(g for g in events if group[g] == i) for i in range(count)]
    parts.sort(key=lambda p: (-len(p), p))
    dev, *clusters = parts
    assert len(dev) == 17
    selected = set(events) - set(dev)
    participants = {(g, person) for g in selected for person in attendance[g]}
    assert not {p for _, p in participants} & set.union(*(attendance[g] for g in dev))
    bits = {"true": 1, "false": 0}
    swipes = {}
    for r in records("swiping"):
        g = r["event_id"]
        if g in selected:
            key = g, r["swiper_user_id"], r["swipee_user_id"]
            assert key not in swipes
            swipes[key] = bits[r["liked"]]
    cards = defaultdict(dict)
    for r in records("mixmosa"):
        g, u, v = r["event_id"], r["male_user_id"], r["female_user_id"]
        if g in selected:
            x, z = bits[r["does_male_like_female"]], bits[r["does_female_like_male"]]
            assert x == swipes[g, u, v] and z == swipes[g, v, u]
            assert int(r["mutual_interest"]) == x * z and (u, v) not in cards[g]
            cards[g][u, v], cards[g][v, u] = x, z
    paired = sum((g, v, u) in swipes for g, u, v in swipes)
    print(
        "Mixmosa registrations, IDs, swipes, one-way, paired:",
        len(participants),
        len({u for _, u in participants}),
        len(swipes),
        len(swipes) - paired,
        paired // 2,
    )
    return clusters, cards


def northwestern():
    cards = defaultdict(dict)
    for r in records("Eastwick2007short"):
        g, u, v = int(r["gID"]), r["actorID"], r["partnerID"]
        assert (u, v) not in cards[g]
        cards[g][u, v] = int(r["date.again"])
    return [[g] for g in sorted(cards)], cards


def columbia():
    # Calendar dates in order, excluding the capped wave.
    nights = [
        [1],
        [2],
        [3, 4],
        [5],
        [6, 7],
        [8, 9],
        [10, 11],
        [13, 14],
        [15],
        [16, 17],
        [18, 19],
        [20, 21],
    ]
    primary = [[w for w in n if w not in (6, 16, 18, 20)] for n in nights]
    selected = set().union(*primary)
    cards = defaultdict(dict)
    missing, unlinked = set(), 0
    copies = {}
    for r in records("columbia"):
        g, u, v = int(r["wave"]), r["iid"], r["pid"]
        if g == 12:
            continue
        if not v:
            unlinked += 1
            continue
        assert (u, v) not in cards[g]
        cards[g][u, v] = int(r["dec"])
        copies[g, u, v] = int(r["dec_o"]), int(r["match"])
        if g in selected and not any(
            r[k]
            for k in (
                "attr",
                "sinc",
                "intel",
                "fun",
                "amb",
                "shar",
                "like",
                "prob",
                "met",
            )
        ):
            missing.add((g, u, v))
    assert unlinked == 10
    for (g, u, v), (z, y) in copies.items():
        assert cards[g][v, u] == z and cards[g][u, v] * z == y
    clean = {
        g: {
            (u, v): bit
            for (u, v), bit in cards[g].items()
            if (g, u, v) not in missing and (g, v, u) not in missing
        }
        for g in selected
    }
    print(
        "Columbia primary, auxiliary blank rows, yes among them:",
        len(missing),
        sum(cards[g][u, v] for g, u, v in missing),
    )
    return primary, nights, cards, clean


def best_cycles(w):
    """Karp's value, then enumerate simple cycles of arcs with zero dual slack."""
    k = len(w)
    path = [np.zeros(k, dtype=object)]
    for _ in range(k):
        path.append((path[-1][:, None] + w).max(axis=0))
    mean = max(
        min(Fraction(path[k][j] - path[t][j], k - t) for t in range(k))
        for j in range(k)
    )
    if mean == 0:
        return [], 0
    p, q = mean.numerator, mean.denominator
    h = np.max([q * a - i * p for i, a in enumerate(path[:-1])], axis=0)
    slack = h[None, :] - h[:, None] - q * w + p
    assert np.min(slack) == 0
    tight = [np.flatnonzero(row == 0).tolist() for row in slack]

    def extend(c):
        for j in tight[c[-1]]:
            if j == c[0]:
                yield c
            elif j > c[0] and j not in c:
                yield from extend(c + [j])

    cycles = [c for i in range(k) for c in extend([i])]
    return sorted(cycles, key=lambda c: (len(c), c[0], c[:0:-1])), mean


def orient(base, objective, movable=None):
    """Integer pair masses, optimized with reduced lengths and Dijkstra.

    The destination, hops and lexicographic order implement the frozen tie rule.
    The returned mask gives pairs with zero reduced cost on the optimum face.
    """
    n = len(base)
    if movable is None:
        movable = ~np.eye(n, dtype=bool)
    mass = np.where(movable & (objective > 0), base + base.T, base)
    mass[movable & (objective < 0)] = 0
    deficit = base.sum(axis=1) - mass.sum(axis=1)
    price = np.zeros(n, dtype=object)
    while (deficit > 0).any():
        start = int(np.argmax(deficit > 0))
        todo = [(0, 0, (start,))]
        seen = {}
        while todo:
            d, steps, route = heapq.heappop(todo)
            i = route[-1]
            if i in seen:
                continue
            seen[i] = d, route
            for j in range(n):
                if j in seen or not movable[i, j] or not mass[j, i]:
                    continue
                cost = price[i] - price[j] - objective[i, j]
                assert cost >= 0
                heapq.heappush(todo, (d + cost, steps + 1, route + (j,)))
        end = min(
            (i for i in seen if deficit[i] < 0),
            key=lambda i: (seen[i][0] + price[i], i),
        )
        far = max(d for d, _ in seen.values())
        for i in range(n):
            price[i] += seen[i][0] if i in seen else far
        route = seen[end][1]
        edges = list(pairwise(route))
        step = min(deficit[start], -deficit[end], *(mass[j, i] for i, j in edges))
        for i, j in edges:
            mass[i, j] += step
            mass[j, i] -= step
        deficit[start] -= step
        deficit[end] += step
    reduced = price[:, None] - price[None, :] - objective
    assert not np.any(movable & (mass.T > 0) & (reduced < 0))
    assert np.min(mass) >= 0 and np.array_equal(mass + mass.T, base + base.T)
    assert np.array_equal(mass.sum(axis=1), base.sum(axis=1))
    return mass, movable & (reduced == 0)


@cache
def equations(n):
    # Uncollapsed variables are probabilities of ordered pairs of *people*.
    i, j = np.where(~np.eye(n, dtype=bool))
    origin = np.eye(n)[i].T
    pair = np.zeros((len(i) // 2, len(i)))
    pair[:, i < j] = np.eye(len(i) // 2)
    reverse = np.zeros((n, n), dtype=int)
    reverse[i, j] = np.arange(len(i))
    pair[:, reverse[j[i < j], i[i < j]]] = np.eye(len(i) // 2)
    return (
        i,
        j,
        np.vstack([origin, pair]),
        np.vstack([origin - np.eye(n)[j].T, np.ones(len(i))]),
    )


def lp(a, b, base, changed, best):
    """Float LP checks, no type grouping and no feedback from measured payoffs."""
    i, j, eq, flow = equations(len(a))
    y = a * b
    pi = y / y.sum()
    assert np.max(abs(base[i, j] - pi[i] * pi[j] / (1 - pi[i]))) < TOL
    w = a[i] * y[j] - y[i] * a[j]
    free = linprog(-w, A_eq=flow, b_eq=np.r_[np.zeros(len(a)), 1.0])
    assert free.success and abs(free.fun + best) < TOL
    # Conditional branches include the first-answer probability in their reward.
    for matrix, reward in zip(
        changed, ((1 - a[i]) * y[j], y[i] + (a[i] - y[i]) * y[j]), strict=True
    ):
        fit = linprog(-reward, A_eq=eq, b_eq=eq @ base[i, j])
        assert fit.success and abs(fit.fun + matrix[i, j] @ reward) < TOL


def choose(features, verify):
    """Construct frozen policies and additional direct controls using peer counts alone."""
    unique = sorted(set(features))
    ids = np.array([unique.index(f) for f in features])
    count = np.bincount(ids).astype(object)
    d = lcm(*(n + 2 for n, _, _ in unique))
    a = np.array([(s + 1) * (d // (n + 2)) for n, s, _ in unique], dtype=object)
    b = np.array([(t + 1) * (d // (n + 2)) for n, _, t in unique], dtype=object)
    wt = a * b
    w = np.outer(a, wt) - np.outer(wt, a)
    cycles, value = best_cycles(w)
    # Common integer denominator for the no-replacement product baseline.
    total = count @ wt
    denom = total * lcm(*(total - wt))
    unit = np.outer(wt * (denom // (total * (total - wt))), wt)
    pairs = np.outer(count, count) - np.diag(count)
    base = pairs * unit
    assert base.sum() == denom
    fixed = [orient(base, sign * w) for sign in (-1, 1)]

    def expand(q):
        split = np.divide(q, pairs, where=pairs != 0, out=np.zeros_like(q))
        matrix = (split[np.ix_(ids, ids)] / denom).astype(float)
        np.fill_diagonal(matrix, 0.0)
        return matrix

    baseline = expand(base)
    changed = [expand(q) for q, _ in fixed]
    a, b = [(v[ids] / d).astype(float) for v in (a, b)]
    if verify:
        assert cycles  # Every primary unit has a strictly positive model optimum.
        lp(a, b, baseline, changed, float(value / (d**3)))
    if cycles:
        fwd = np.zeros_like(baseline)
        c = cycles[0]
        for u, v in zip(c, c[1:] + c[:1], strict=True):
            fwd[np.ix_(ids == u, ids == v)] = 1 / (len(c) * count[u] * count[v])
    else:
        n = len(ids)
        fwd = (1 - np.eye(n)) / (n * (n - 1))
    policies = {
        "forward": [fwd.T, fwd],
        "backward": [fwd, fwd.T],
        "product": [baseline] * 2,
        "product_change": changed,
    }

    # Both greedy controls retain the protocol's tie convention.
    scores = a * b
    first = np.abs(scores - scores.max()) <= 1e-12
    offered = np.broadcast_to(scores, baseline.shape).copy()
    np.fill_diagonal(offered, -np.inf)
    ties = np.abs(offered - offered.max(axis=1, keepdims=True)) <= 1e-12
    second = ties / ties.sum(axis=1, keepdims=True)
    policies["top_product"] = [(first / first.sum())[:, None] * second] * 2
    first_product = baseline.sum(axis=1, keepdims=True)
    policies["direct_second"] = [first_product * second] * 2
    # Post hoc controls with at most ONE reverse check, after both X queries.
    premium = a * np.maximum(0, b[None, :] - b[:, None])
    np.fill_diagonal(premium, -np.inf)
    tied = np.abs(premium - premium.max(axis=1, keepdims=True)) <= 1e-12
    when_yes = tied / tied.sum(axis=1, keepdims=True)
    value = (1 - a) * offered.max(axis=1) + a * (b + premium.max(axis=1))
    best_first = np.abs(value - value.max()) <= 1e-12
    for key, initial in (
        ("single_fixed", first_product),
        ("single_best", (best_first / best_first.sum())[:, None]),
    ):
        policies[key] = [initial * second, initial * when_yes]
    return policies, b, (cycles, fixed, ids, count, base, denom)


def envelope(x, y, state):
    """Retrospective oracle bounds over all symmetric optima, never a policy."""
    cycles, fixed, ids, count, base, denom = state
    s = lcm(*count)
    a, b = (
        np.array(
            [int(t[ids == i].sum()) * (s // n) for i, n in enumerate(count)],
            dtype=object,
        )
        for t in (x, y)
    )
    observed = np.outer(a, b) - np.outer(b, a)
    free = [
        2
        * sum(observed[i, j] for i, j in zip(c, c[1:] + c[:1], strict=True))
        / (len(c) * s**2)
        for c in cycles
    ] or [0.0]
    result = {"discovery.low": min(free), "discovery.high": max(free)}
    for sign, key in [(-1, "low"), (1, "high")]:
        score = 0
        for branch, (q, mask) in zip((-1, 1), fixed, strict=True):
            optimum, _ = orient(q, sign * branch * observed, mask)
            score += branch * ((optimum - base) * observed).sum()
        result["replacement." + key] = score / (2 * denom * s**2)
    return result


PRIMARY = {
    "discovery": ("forward", "backward"),
    "replacement": ("product_change", "product"),
}


def problem(event, u):
    partners = sorted(v for i, v in event if i == u)
    features = []
    for v in partners:
        peers = [j for i, j in event if i == v and j != u]
        features.append(
            (
                len(peers),
                sum(event[j, v] for j in peers),
                sum(event[v, j] for j in peers),
            )
        )
    return partners, features


def score(event, u, verify):
    partners, features = problem(event, u)
    policies, b, state = choose(features, verify)
    x = np.array([event[u, v] for v in partners])
    z = np.array([event[v, u] for v in partners])
    y = x * z
    result = envelope(x, y, state)
    result["other_dyads"] = sum(n for n, _, _ in features)
    # After both focal queries, try higher b first on double yes, mixing ties.
    prefer = (1 + np.sign(b[:, None] - b[None, :])) / 2
    saved = np.outer(x, x) * (prefer * z[:, None] + (1 - prefer) * z[None, :])
    audit = np.outer(y, 1 - x) + np.outer(1 - x, y)
    verified = audit + saved
    reports = {}
    for name, (no, yes) in policies.items():
        p = np.where(x[:, None], yes, no)
        assert p.min() >= 0 and abs(p.sum() - 1) < TOL and np.trace(p) == 0
        reports[name] = np.bincount(
            (2 * x[:, None] + x[None, :]).ravel(), weights=p.ravel(), minlength=4
        )
        result[name] = (p * np.maximum.outer(y, y)).sum()
        if name in {"forward", "backward", "product", "product_change"}:
            result[name + ".audit"] = (p * audit).sum()
            result[name + ".audit_cost"] = reports[name][1:3].sum()
            result[name + ".one"] = (p * verified).sum()
            result[name + ".one_cost"] = 1 - reports[name][0]
        if name.startswith("single_"):
            result[name + ".verified"] = (p * verified).sum()
            result[name + ".checks"] = 1 - reports[name][0]
            assert result[name + ".verified"] <= result[name] + TOL
            continue
        result[name + ".checks"] = (p * np.add.outer(x, x)).sum()
        result[name + ".early"] = result[name + ".checks"] - (p * saved).sum()
    for key, (left, right) in PRIMARY.items():
        for a, b0 in zip(policies[left], policies[right], strict=True):
            delta = a - b0
            assert (
                np.max(abs(delta + delta.T)) < TOL
                and np.max(abs(delta.sum(axis=1))) < TOL
            )
        assert np.max(abs(reports[left] - reports[right])) < TOL
        assert abs(result[left + ".early"] - result[right + ".early"]) < TOL
        result[key] = diff = result[left] - result[right]
        for ending in (".audit", ".one"):
            assert abs(result[left + ending] - result[right + ending] - diff) < TOL
        assert result[key + ".low"] - TOL < diff < result[key + ".high"] + TOL
    return result


def summarize(name, clusters, cards, target=None):
    labels, profiles, dyads, users = [], [], 0, set()
    for label, group in enumerate(clusters):
        for g in group:
            event = cards[g]
            assert all(
                (v, u) in event and u != v and x in (0, 1)
                for (u, v), x in event.items()
            )
            dyads += len(event) // 2
            for u in sorted({u for u, _ in event}):
                if sum(i == u for i, _ in event) >= 2:
                    users.add(u)
                    labels.append(label)
                    profiles.append(
                        score(
                            event,
                            u,
                            verify=name in ("mixmosa", "columbia", "northwestern"),
                        )
                    )
    print(
        name,
        "dyads, participant-events, IDs:",
        dyads,
        len(profiles),
        len(users),
        flush=True,
    )
    if target:
        assert len(profiles) == target["participant_events"]
        assert dyads == target["audit"]["accepted_dyads"]
        assert len(clusters) == target["clusters"]
    by = {
        key: np.bincount(labels, weights=[p[key] for p in profiles])
        / np.bincount(labels)
        for key in profiles[0]
    }
    for key in PRIMARY:
        vals = np.array([p[key] for p in profiles])
        varied = sum(p[key + ".high"] - p[key + ".low"] > TOL for p in profiles)
        print(
            key,
            "changed by tie, low/nominal/high positive clusters:",
            varied,
            [int(sum(by[key + s] > TOL)) for s in (".low", "", ".high")],
        )
        if target:
            expected = target["contrasts"][key]
            assert np.max(abs(by[key] - expected["cluster_deltas"])) < 1e-10
            assert abs(vals.mean() - expected["event_person_mean"]) < 1e-10
            for sign, tag in ((1, "positive_units"), (-1, "negative_units")):
                assert np.sum(sign * vals > TOL) == expected[tag]
            for r, tag in [(1, "drop_one"), (2, "drop_two")]:
                rest = [np.mean(c) for c in combinations(by[key], len(clusters) - r)]
                assert (
                    np.max(abs(np.array([min(rest), max(rest)]) - expected[tag]))
                    < 1e-10
                )
    means = {k: float(v.mean()) for k, v in by.items()}
    if target:
        for key, value in target["cluster_weighted"].items():
            if key.startswith("level."):
                _, policy, metric = key.split(".")
                if policy in means and metric in ("any_mutual", "reverse_checks"):
                    assert (
                        abs(
                            means[
                                policy
                                + (".checks" if metric == "reverse_checks" else "")
                            ]
                            - value
                        )
                        < 1e-10
                    )
        assert (
            abs(means["other_dyads"] - target["cluster_weighted"]["other_dyads"]) < 1e-9
        )
    print({k: round(v, 8) for k, v in means.items()}, flush=True)
    return by


def followup(groups, cards):
    """Outer bounds, with no named subsets constructed and no cross-report joins."""
    key = DATA / "columbia-key.doc"
    assert hashlib.sha256(key.read_bytes()).hexdigest() == (
        "bd8a332159f4eee9e32ab3ab841801863b98e9b75196a40fa64d288d4bfc056e"
    )
    answers = defaultdict(set)
    incomplete = set()
    selected = set().union(*groups)
    for r in records("columbia"):
        g = int(r["wave"])
        if g in selected:
            if not r["pid"]:
                incomplete.add(g)
            answers[g, r["iid"]].add((r["date_3"], r["numdat_3"]))
    print(
        "Follow-up: participants, consistent codes, 1, 2, 0, blank:",
        len(answers),
        sum(len(v) == 1 for v in answers.values()),
        *(
            sum(len(v) == 1 and next(iter(v))[0] == code for v in answers.values())
            for code in ("1", "2", "0", "")
        ),
    )
    tally = Counter()

    def allowed(g, u, m):
        info = answers[g, u]
        if g not in incomplete and len(info) == 1:
            answer, amount = next(iter(info))
            try:
                k = Fraction(amount) if amount else None
            except (ValueError, ZeroDivisionError):
                k = -1
            if answer == "1" and m:
                if k is None:
                    tally["nonempty"] += 1
                    return range(1, m + 1)
                if 1 <= k <= m and int(k) == k:
                    tally["exact"] += 1
                    return [int(k)]
            if answer == "2" and k in (0, None):
                tally["none"] += 1
                return [0]
        tally["unrestricted"] += 1
        return range(m + 1)

    means = []
    for night in groups:
        n, values = 0, np.zeros((2, 2, 2))
        for g in night:
            event = cards[g]
            for u in sorted({i for i, _ in event}):
                partners, features = problem(event, u)
                if len(partners) < 2:
                    continue
                policies, _, _ = choose(features, verify=False)
                x = np.array([event[u, j] for j in partners])
                y = x * np.array([event[j, u] for j in partners])
                m = int(y.sum())
                counts = allowed(g, u, m)
                for i, (left, right) in enumerate(PRIMARY.values()):
                    plan = np.asarray(policies[left]) - policies[right]
                    path = plan[x, np.arange(len(x))]
                    d = np.sort(path.sum(axis=0)[y == 1])
                    assert abs(d.sum() - (path * np.maximum.outer(y, y)).sum()) < TOL
                    for j, sizes in enumerate((range(m + 1), counts)):
                        values[i, j, 0] += min(d[:k].sum() for k in sizes)
                        values[i, j, 1] += max(d[m - k :].sum() for k in sizes)
                n += 1
        means.append(values / n)
    assert len(answers) == sum(tally.values()) == 474
    print("Follow-up constraints:", dict(tally))
    for key, bounds in zip(PRIMARY, np.mean(means, axis=0), strict=True):
        print(
            key, "all subsets, then follow-up restrictions:", bounds.round(9).tolist()
        )


def panels(archive):
    """Post hoc shared reference batches, each with a disjoint focal holdout."""
    rng = np.random.default_rng(2026122501)
    columns = (
        "discovery",
        "replacement",
        "changed",
        "single_fixed.verified",
        "single_fixed.checks",
        "references",
        "references_after_reuse",
    )

    def batch(event, refs, test):
        # Policies can depend on the roster, but all rates use only refs.
        assert not set(refs) & set(test)
        available = {(i, j) for i, j in event if i in refs}
        known = {}
        for u in test:
            partners = tuple(sorted(j for i, j in event if i == u))
            if partners not in known:
                features = []
                for v in partners:
                    peers = [i for i in refs if (i, v) in available]
                    features.append(
                        (
                            len(peers),
                            sum(event[i, v] for i in peers),
                            sum(event[v, i] for i in peers),
                        )
                    )
                policies, b, _ = choose(features, verify=False)
                known[partners] = policies, b, sum(f[0] for f in features)
            rules, b, charged = known[partners]
            x = np.array([event[u, v] for v in partners])
            y = x * np.array([event[v, u] for v in partners])
            success = np.maximum.outer(y, y)

            routes = {
                k: np.where(x[:, None], yes, no) for k, (no, yes) in rules.items()
            }
            gains = {
                key: ((routes[left] - routes[right]) * success).sum()
                for key, (left, right) in PRIMARY.items()
            }

            # When both say yes the single check goes to the larger b, splitting ties.
            prefer = (1 + np.sign(b[:, None] - b[None, :])) / 2
            first = x[:, None] * (1 - x[None, :] * (1 - prefer))
            confirmed = first * y[:, None] + first.T * y[None, :]
            once = routes["single_fixed"]
            yield [
                gains["discovery"],
                gains["replacement"],
                (routes["product_change"] * success).sum(),
                (once * confirmed).sum(),
                (once * np.maximum.outer(x, x)).sum(),
                charged,
                len(available) / len(test),
            ]

    def event_scores(event):
        users = sorted({i for i, _ in event})
        same, opposite = {users[0]}, set()
        while True:
            n = len(same) + len(opposite)
            opposite.update(j for i, j in event if i in same)
            same.update(i for i, j in event if j in opposite)
            if len(same) + len(opposite) == n:
                break
        assert not opposite & same and opposite | same == set(users)
        assert all((i in same) != (j in same) for i, j in event)
        for side in (same, opposite):
            ordered = rng.permutation(sorted(side)).tolist()
            a, b = ordered[: len(ordered) // 2], ordered[len(ordered) // 2 :]
            yield from batch(event, a, b)
            yield from batch(event, b, a)

    def source_scores(groups, cards):
        return np.mean(
            [
                np.mean([row for g in group for row in event_scores(cards[g])], axis=0)
                for group in groups
            ],
            axis=0,
        )

    draws = np.array(
        [[source_scores(*source) for source in archive.values()] for _ in range(32)]
    )
    for name, sample in [
        *zip(archive, draws.transpose(1, 0, 2), strict=True),
        ("equal_source", draws.mean(axis=1)),
    ]:
        mean, se = (
            np.mean(sample, axis=0),
            np.std(sample, axis=0, ddof=1) / np.sqrt(len(draws)),
        )
        print(
            name,
            "conditional mean (MC standard error)",
            {
                key: (round(float(m), 8), round(float(s), 8))
                for key, m, s in zip(columns, mean, se, strict=True)
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument(
        "--panels", action="store_true", help="run only disjoint holdout batches"
    )
    options.add_argument(
        "--followup", action="store_true", help="Columbia follow-up bounds only"
    )
    args = parser.parse_args()
    primary, sensitivity, raw, clean = columbia()
    if args.followup:
        followup(primary, raw)
        return
    archive = {
        "mixmosa": mixmosa(),
        "columbia": (primary, raw),
        "northwestern": northwestern(),
    }
    if args.panels:
        panels(archive)
        return
    held = json.loads((HERE / "reserved.json").read_text())
    results = [summarize(k, *data, held[k]) for k, data in archive.items()]
    means = {k: float(np.mean([r[k].mean() for r in results])) for k in results[0]}
    print("Equal-source", {k: round(v, 9) for k, v in means.items()})
    for key in PRIMARY:
        assert (
            abs(means[key] - held["combined"]["equal_source"][f"gap.{key}.any_mutual"])
            < 1e-10
        )
        by = np.concatenate([r[key] for r in results])
        assert np.sum(by > TOL) == held["combined"]["tests"][key]["positive"] == 22
        # Hoeffding's extremal tail at this threshold, under independent groups.
        tail = sum(comb(len(by), j) for j in range(22, len(by) + 1)) / 2 ** len(by)
        assert abs(tail - held["combined"]["tests"][key]["sign_p"]) < 1e-10
        assert abs(2 * tail - held["combined"]["tests"][key]["bonferroni"]) < 1e-10
    assert all(
        np.array_equal(r["discovery"] > TOL, r["replacement"] > TOL) for r in results
    )
    summarize(
        "sensitivity",
        sensitivity,
        raw,
        json.loads((HERE / "sensitivity.json").read_text()),
    )
    summarize("Columbia, excluding dyads with blank auxiliary ratings", primary, clean)


if __name__ == "__main__":
    main()
