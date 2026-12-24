"""Key coverage on all sources, response diagnostics on Mixmosa development only."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from statistics import fmean

import cards


def check_structure() -> None:
    dates = cards._keys("mixmosa")
    swipes = cards._keys("swiping")
    attend = cards._keys("attendance")
    for rows in (dates, swipes, attend):
        assert len(rows) == len(set(rows))
        assert cards._components(rows) == cards._mix_groups()
    seats = set(attend)
    assert all((g, i, i) in seats for g, u, v in swipes + dates for i in (u, v))
    assert not {u for _, u, _ in dates} & {v for _, _, v in dates}
    paired = set(dates) | {(g, v, u) for g, u, v in dates}
    edges = set(swipes)
    both = {(g, u, v) for g, u, v in edges if (g, v, u) in edges}
    assert paired <= both
    print(
        "Mixmosa",
        len(seats),
        "attendances,",
        len({u for _, u, _ in seats}),
        "IDs,",
        len(edges),
        "swipes,",
        len(edges - both),
        "one-way,",
        len(both - paired) // 2,
        "paired but absent from interactions",
    )
    print(
        len(dates),
        "published dyads,",
        len({i for _, u, v in dates for i in (u, v)}),
        "IDs, dyad counts by component",
        [sum(g in component for g, _, _ in dates) for component in cards._mix_groups()],
    )
    print(
        "Excess repeated pairs across events",
        len(dates) - len({(u, v) for _, u, v in dates}),
    )
    for name, waves in (
        ("Eastwick2007short", None),
        ("columbia", range(1, 22)),
        ("columbia", cards.NON_QUOTA_WAVES),
        ("columbia", cards.COLUMBIA_WAVES),
    ):
        keys = [k for k in cards._keys(name) if waves is None or int(k[0]) in waves]
        linked = {(g, u, v) for g, u, v in keys if v}
        assert len(linked) == sum(bool(v) for _, _, v in keys)
        assert all((g, v, u) in linked and u != v for g, u, v in linked)
        participants = {u for _, u, _ in keys}
        assert len(participants) == len({(g, u) for g, u, _ in keys})
        print(
            name,
            len({g for g, _, _ in keys}),
            "events,",
            len(participants),
            "IDs,",
            len(keys),
            "rows,",
            len(keys) - len(linked),
            "blank partner IDs,",
            len(linked) // 2,
            "bilateral dyads",
        )


def concordance(event: cards.Event, u: int, reciprocal: bool):
    # A separate diagnostic per focal participant. All of that participant's
    # edges are excluded from every candidate's reference panel.
    scores = []
    for v, (x, z) in event[u].items():
        if reciprocal and not x:
            continue
        panel = [card for peer, card in event[v].items() if peer != u]
        features = [
            Fraction(1 + sum(card[i] for card in panel), 2 + len(panel)) for i in (1, 0)
        ]
        scores.append((z if reciprocal else x, features))
    pairs = [
        (a, b) if y > t else (b, a)
        for (y, a), (t, b) in combinations(scores, 2)
        if y != t
    ]
    if pairs:
        return [
            fmean((a[k] > b[k]) + 0.5 * (a[k] == b[k]) for a, b in pairs)
            for k in (0, 1)
        ]
    return None


def check_development() -> None:
    events = cards.load_development()
    rows = [row for event in events for row in event.values()]
    assert all(
        event[v][u] == (z, x)
        for event in events
        for u in event
        for v, (x, z) in event[u].items()
    )
    counts = Counter(card for row in rows for card in row.values())
    print(
        "Development",
        len(events),
        "events,",
        len({u for event in events for u in event}),
        "IDs,",
        len(rows),
        "participant-events,",
        sum(counts.values()) // 2,
        "dyads",
    )
    print(
        "Dyads with 0, 1 or 2 positive responses",
        counts[0, 0] // 2,
        counts[1, 0],
        counts[1, 1] // 2,
    )
    triples = []
    for row in rows:
        if len(row) >= 3:
            kinds = Counter(x + x * z for x, z in row.values())
            triples.append((kinds[0] * kinds[1] * kinds[2], comb(len(row), 3)))
    print(
        "Participant-events with at least three options",
        len(triples),
        "and with a potentially distinguishing triple",
        sum(a > 0 for a, _ in triples),
    )
    print(
        "Distinguishing and total triples",
        sum(a for a, _ in triples),
        sum(b for _, b in triples),
        "participant-event mean fraction",
        fmean(a / b for a, b in triples),
    )
    for reciprocal in (False, True):
        eligible = [
            s
            for event in events
            for u in event
            if (s := concordance(event, u, reciprocal))
        ]
        print(
            "Z given X=1" if reciprocal else "X",
            len(eligible),
            "eligible participant-events,",
            "concordance for approval received and given",
            *map(fmean, zip(*eligible)),
        )


if __name__ == "__main__":
    check_structure()
    check_development()
