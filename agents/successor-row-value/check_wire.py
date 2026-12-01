"""Independent Python wire decoder. Check first screens and event ranks from sampled refreshes."""

import argparse
import struct

import numpy as np
from data import HERE
from external import TEST as OTTO
from inference import write
from news import TEST as NEWS
from selection import locked
from trial import Trial


def decode(data):
    at = 0

    def uint(n):
        nonlocal at
        if at + n > len(data):
            raise ValueError("short packet")
        x = int.from_bytes(data[at : at + n], "little")
        at += n
        return x

    def variable():
        x = 0
        for i in range(5):
            b = uint(1)
            x |= (b & 127) << (7 * i)
            if b < 128:
                return x
        raise ValueError("long varint")

    flags = uint(1)
    rowmap = {}
    if flags & 64:
        mode = flags & 7
        _depth = uint(1)
        policy = uint(2)
        rows = uint(2)
        n = uint(2)
        promote = policy >> 12
        dictionary = [uint(4) for _ in range(n)]
        for i in range(rows):
            ids = [
                uint(4) if mode == 2 else dictionary[uint(1)] for _ in range(uint(1))
            ]
            if mode == 2:
                dictionary.extend(v for v in ids if v not in dictionary)
            if ids:
                rowmap[dictionary[i]] = ids[:promote]
        fallback = dictionary
        repeat = bool(flags & 8)
        exclude = bool(flags & 128)
    else:
        mode = flags & 7
        f = uint(1)
        n = uint(2)
        rows = uint(2)
        if uint(2) != 1:
            raise ValueError("unsupported version")
        w = 1 if n <= 256 else 2
        if mode == 0:
            fallback = [uint(4) for _ in range(f)]
            dictionary = []
        else:
            if mode == 3:
                dictionary = list(
                    np.cumsum([variable() for _ in range(n)], dtype=np.int64)
                )
            else:
                dictionary = [uint(4) for _ in range(n)]
            fallback = (
                [dictionary[uint(w)] for _ in range(f)] if mode == 3 else dictionary[:f]
            )
        for i in range(rows):
            key = uint(4) if mode == 0 else dictionary[i if mode == 2 else uint(w)]
            values = [
                uint(4) if mode == 0 else dictionary[uint(w)] for _ in range(uint(1))
            ]
            if values:
                rowmap[key] = values
        repeat = bool(flags & 8)
        exclude = bool(flags & 16)
    assert at == len(data)
    return fallback, rowmap, repeat, exclude


def ranking(decoded, h):
    fallback, rows, repeat, exclude = decoded
    recent = list(reversed(h)) if repeat and len(h) > 1 else []
    order = recent + (list(rows.get(h[-1], [])) if len(h) > 1 else []) + list(fallback)
    return list(dict.fromkeys(int(i) for i in order if not exclude or i not in h))[:10]


def audit(ds):
    roles = locked(ds)
    out = []
    for date in OTTO if ds == "otto" else NEWS:
        t = Trial(ds, date, "test")
        pick = np.sort(
            np.random.default_rng(1842).choice(
                len(t.q), min(len(t.q), 400), replace=False
            )
        )
        by = {}
        for slot in pick:
            by.setdefault(int(t.groups[slot]), []).append(int(slot))
        nslates = 0
        packets = 0
        all_wire = 0
        first = {}
        needed = {
            t.index[roles[k]]
            for k in [
                "reference",
                "exact",
                "history",
                "simple",
                "value",
                "secondary_simple",
                "secondary_value",
                "prior_pruning",
                "learned",
                "empirical",
                "half_simple",
                "half_value",
            ]
        }
        with (t.dir / "packets.bin").open("rb") as f:
            for g in range(len(t.a)):
                for k in range(len(t.names)):
                    length = struct.unpack("<I", f.read(4))[0]
                    all_wire += 1
                    assert length == int(t.bytes[k, g]) and length + 20 <= 1024
                    if k not in needed or g not in by:
                        f.seek(length, 1)
                        continue
                    packet = decode(f.read(length))
                    packets += 1
                    for slot in by[g]:
                        raw = t.q[slot, 3:9].tolist()
                        screen = ranking(packet, raw[:1])
                        assert screen == first.setdefault(slot, screen)
                        for n in range(1, int(t.q[slot, 2])):
                            pred = ranking(packet, raw[:n])
                            target = raw[n]
                            value = pred.index(target) + 1 if target in pred else 0
                            assert value == t.ranks[k, slot, n - 1]
                            nslates += 1
            assert not f.read(1)
        assert len(first) == len(pick)
        out.append(
            {
                "dataset": ds,
                "origin": date,
                "initial_refreshes_compared": len(first),
                "sampled_refreshes": len(pick),
                "stream_packets_checked": all_wire,
                "distinct_packets_independently_decoded": packets,
                "slates_independently_validated": nslates,
            }
        )
    write(HERE / "results" / f"{ds}-decoder-audit.csv", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    audit(p.parse_args().dataset)
