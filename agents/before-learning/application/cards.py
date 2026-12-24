"""Bilateral cards. Only the largest Mixmosa component is open for development."""

import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

type Event = dict[int, dict[int, tuple[int, int]]]
type Key = tuple[bytes, bytes, bytes]  # event, actor, partner (local source keys)

DATA = Path(__file__).resolve().parents[3] / "artifacts/before-learning/application"
SHA256 = {
    "mixmosa": "2b07987b0926a7aa3b5d82298d7eb7345fb34cf61713d7435012b5f85a302808",
    "swiping": "10e139764f978a3ca595b7e0721276a2d8dc07f2b5b2533c128e495d6b1a7aa8",
    "attendance": "52351cb30d4a5d69356507ad2aa9876d97263716a6f9e1e72e17d3eda6832978",
    "Eastwick2007short": "41f3f5a49318d9848b5bf901313a2f93a3a1b122fa4643a253bfea609ba070e1",
    "columbia": "fda9a924b18880fabe6c7a71961cff20aa3c7cc2a5aa8d6e823c2fc41893814c",
}
# The Columbia codebook assigns some waves to the same evening. Wave 12 had a cap.
NIGHTS = (
    (1,),
    (2,),
    (3, 4),
    (5,),
    (6, 7),
    (8, 9),
    (10, 11),
    (12,),
    (13, 14),
    (15,),
    (16, 17),
    (18, 19),
    (20, 21),
)
NON_QUOTA_WAVES = tuple(w for night in NIGHTS for w in night if w != 12)
COLUMBIA_WAVES = tuple(w for w in NON_QUOTA_WAVES if w not in (6, 16, 18, 20))


def _read(name: str) -> list[bytes]:
    data = (DATA / f"{name}.csv").read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256[name]:
        raise ValueError(f"Unexpected revision of {name}.csv")
    return data.splitlines()


def _key(name: str, row: bytes) -> Key:
    # Only use fields before any decisions. All four prefixes are simple CSV
    # at these revisions. Columbia has quoted commas later in the row.
    if name == "columbia":
        prefix = row.split(b",", 12)
        return prefix[5], prefix[0], prefix[11]
    if name == "swiping":
        _, a, b, g, _ = row.split(b",", 4)
        return g, a, b
    if name == "attendance":
        _, a, g, _ = row.split(b",", 3)
        return g, a, a
    g, a, b, _ = row.split(b",", 3)
    return g.strip(b'"'), a.strip(b'"'), b.strip(b'"')


def _keys(name: str) -> list[Key]:
    return [_key(name, row) for row in _read(name)[1:]]


def _components(keys: list[Key]) -> list[list[bytes]]:
    """Join events sharing a participant, including chains of overlaps."""
    people = defaultdict(set)
    for g, a, b in keys:
        people[g].update((a, b))
    groups = []
    while people:
        g, members = people.popitem()
        group = [g]
        while linked := [h for h in people if people[h] & members]:
            for h in linked:
                group.append(h)
                members.update(people.pop(h))
        groups.append(sorted(group))
    return sorted(groups, key=lambda group: (-len(group), group))


def _mix_groups() -> list[list[bytes]]:
    groups = _components(_keys("attendance"))
    if [len(group) for group in groups] != [17, 5, 3, 2, 1, 1, 1]:
        raise ValueError("Mixmosa event components changed")
    return groups


def _reserved_groups(source: str, waves=None) -> list[list[bytes]]:
    if source == "columbia":
        chosen = COLUMBIA_WAVES if waves is None else tuple(waves)
        if (
            not chosen
            or len(set(chosen)) != len(chosen)
            or not set(chosen) <= set(NON_QUOTA_WAVES)
        ):
            raise ValueError("Expected a nonempty subset of nonquota waves")
        return [
            [str(w).encode() for w in night if w in chosen]
            for night in NIGHTS
            if set(night).intersection(chosen)
        ]
    if waves is not None:
        raise ValueError("Only Columbia supports wave selection")
    if source == "northwestern":
        return [
            [g] for g in sorted({g for g, _, _ in _keys("Eastwick2007short")}, key=int)
        ]
    if source == "mixmosa":
        return _mix_groups()[1:]
    raise ValueError("Expected mixmosa, northwestern or columbia")


def cluster_labels(source: str, *, waves=None) -> list[int]:
    """One source-local cluster number per reserved event, without decisions."""
    return [i for i, group in enumerate(_reserved_groups(source, waves)) for _ in group]


def _bit(value: str) -> int | None:
    value = value.strip().lower()
    if value in ("", "na", "n/a", "nan"):
        return None
    if value in ("1", "1.0", "true"):
        return 1
    if value in ("0", "0.0", "false"):
        return 0
    raise ValueError("Nonbinary decision code. Check the source before analysis.")


def _selected(
    name: str, allowed: set[bytes], columns: tuple[str, ...], counts: Counter
):
    header, *rows = _read(name)
    fields = next(csv.reader([header.decode("ascii")]))
    indices = [fields.index(col) for col in columns]
    results = {}
    for row in rows:
        key = _key(name, row)
        if key[0] not in allowed:
            continue
        if not key[2]:
            counts["unlinked_rows"] += 1
            continue
        if key in results or key[1] == key[2]:
            raise ValueError("Repeated or self-referential key")
        values = next(csv.reader([row.decode("latin1")], strict=True))
        if len(values) != len(fields):
            raise ValueError("Unexpected column count in a selected row")
        results[key] = tuple(_bit(values[i]) for i in indices)
    return results


def _load(source: str, groups: list[list[bytes]], counts: Counter) -> list[Event]:
    ordered = [g for group in groups for g in group]
    allowed = set(ordered)
    if source == "mixmosa":
        raw = _selected("swiping", allowed, ("liked",), counts)
        copies = _selected(
            "mixmosa",
            allowed,
            ("does_male_like_female", "does_female_like_male", "mutual_interest"),
            counts,
        )
        pairs = list(copies)
    else:
        raw = (
            _selected("columbia", allowed, ("dec", "dec_o", "match"), counts)
            if source == "columbia"
            else _selected("Eastwick2007short", allowed, ("date.again",), counts)
        )
        if any((g, b, a) not in raw for g, a, b in raw):
            raise ValueError("Missing reverse key")
        pairs = [(g, a, b) for g, a, b in raw if a < b]

    labels = {
        v: i for i, v in enumerate(sorted({v for _, a, b in pairs for v in (a, b)}))
    }
    events = {g: {} for g in ordered}
    for g, a, b in pairs:
        u, v = labels[a], labels[b]
        left = events[g].setdefault(u, {})
        right = events[g].setdefault(v, {})
        counts["structural_dyads"] += 1
        if (g, a, b) not in raw or (g, b, a) not in raw or v in left:
            raise ValueError("Missing or duplicate bilateral key")
        x, *forward = raw[g, a, b]
        z, *reverse = raw[g, b, a]
        if x is None or z is None:
            counts["missing_decision"] += 1
            continue
        if source == "mixmosa":
            valid = copies[g, a, b] == (x, z, x * z)
        elif source == "columbia":
            valid = forward == [z, x * z] and reverse == [x, x * z]
        else:
            valid = True
        if not valid:
            counts["failed_copy_check"] += 1
            continue
        left[v], right[u] = (x, z), (z, x)
        counts["accepted_dyads"] += 1
    result = list(events.values())
    counts["empty_participant_events"] += sum(
        not p for event in result for p in event.values()
    )
    return result


def load_development() -> list[Event]:
    """Return Mixmosa development events. event[u][v] holds (u→v, v→u)."""
    counts = Counter()
    result = _load("mixmosa", _mix_groups()[:1], counts)
    if counts["accepted_dyads"] != 1051:
        raise ValueError("Development cohort failed its bilateral checks")
    return result


def load_reserved(
    source: str, *, protocol_frozen=False, waves=None, audit=None
) -> list[Event]:
    """Return selected events and either populate audit or print aggregate checks."""
    if protocol_frozen is not True:
        raise PermissionError("Freeze the protocol before opening reserved decisions")
    counts = Counter()
    result = _load(source, _reserved_groups(source, waves), counts)
    if audit is None:
        print(source, dict(counts))
    else:
        audit.update(dict(counts))
    return result
