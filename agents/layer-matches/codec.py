"""Physical item codes and a self-contained fixed-candidate scoring packet."""

from dataclasses import dataclass
import re
import struct

import numpy as np


DIM = 64
HEADER = struct.Struct("<4sHHBBBBI")
KINDS = ["rb1", "rb2", "rb3", "rb4", "s1g2", "s2g4", "s4g2", "s4g8", "a2g1", "a4g2"]
BY_RATE = {12: ("rb1", "s1g2"), 24: ("rb2", "s2g4", "a2g1"),
           36: ("rb3", "s4g2"), 48: ("rb4", "s4g8", "a4g2")}


def pack_indices(indices, bits):
    """Pack low-index coordinates into the least significant bits of each byte."""
    values = np.asarray(indices, dtype=np.uint8)
    per = 8 // bits
    blocks = values.reshape(len(values), -1, per)
    shifts = np.arange(per, dtype=np.uint8) * bits
    return np.bitwise_or.reduce(blocks << shifts, axis=2)


def unpack_indices(rows, bits):
    shifts = np.arange(8 // bits, dtype=np.uint8) * bits
    return ((rows[:, :, None] >> shifts) & (2**bits - 1)).reshape(len(rows), -1)


def byte_view(values, dtype):
    data = np.ascontiguousarray(values, dtype=dtype)
    return data.reshape(len(data), -1).view(np.uint8)


def from_bytes(rows, dtype):
    return np.ascontiguousarray(rows).view(dtype).astype(np.float32)


def row_bytes(kind):
    if kind.startswith("rb"):
        return int(kind[2:]) * (DIM // 8 + 4)
    bits, groups = (int(x) for x in re.findall(r"\d+", kind))
    return DIM * bits // 8 + groups * (8 if kind[0] == "a" else 2)


def encode(values, kind):
    values = np.asarray(values, dtype=np.float32)
    if kind.startswith("rb"):
        residual = values.copy()
        blocks = []
        for _ in range(int(kind[2:])):
            scale = np.mean(np.abs(residual), axis=1, keepdims=True)
            sign = residual >= 0
            blocks.extend((byte_view(scale, "<f4"), pack_indices(sign, 1)))
            residual -= np.where(sign, scale, -scale)
        return np.concatenate(blocks, axis=1)
    bits, groups = (int(x) for x in re.findall(r"\d+", kind))
    block = values.reshape(len(values), groups, DIM // groups)
    last = 2**bits - 1
    if kind[0] == "a":
        lo = block.min(axis=2, keepdims=True)
        step = (block.max(axis=2, keepdims=True) - lo) / last
        indices = np.rint((block - lo) / np.maximum(step, 1e-20)).clip(0, last)
        prefix = [byte_view(lo, "<f4"), byte_view(step, "<f4")]
    else:
        scale = np.sqrt(np.mean(block**2, axis=2, keepdims=True)) * {1: 0.80, 2: 0.51, 4: 0.16}[bits]
        for _ in range(5):
            codes = np.rint((block / np.maximum(scale, 1e-20) + last) / 2).clip(0, last)
            levels = 2 * codes - last
            scale = (block * levels).sum(axis=2, keepdims=True) / (levels**2).sum(axis=2, keepdims=True)
        scale = scale.astype("<f2").astype(np.float32)
        indices = np.rint((block / np.maximum(scale, 1e-20) + last) / 2).clip(0, last)
        prefix = [byte_view(scale, "<f2")]
    rows = np.concatenate([*prefix, pack_indices(indices, bits)], axis=1)
    assert rows.shape == (len(values), row_bytes(kind))
    return rows


def decode(rows, kind):
    if rows.shape[1] != row_bytes(kind):
        raise ValueError(f"wrong width for {kind}: {rows.shape[1]}")
    if kind.startswith("rb"):
        out = np.zeros((len(rows), DIM), dtype=np.float32)
        for offset in range(0, rows.shape[1], 12):
            scale = from_bytes(rows[:, offset:offset + 4], "<f4")
            sign = unpack_indices(rows[:, offset + 4:offset + 12], 1)
            out += np.where(sign, scale, -scale)
        return out
    bits, groups = (int(x) for x in re.findall(r"\d+", kind))
    suffix = DIM * bits // 8
    indices = unpack_indices(rows[:, -suffix:], bits).astype(np.float32).reshape(len(rows), groups, -1)
    if kind[0] == "a":
        lo = from_bytes(rows[:, :4 * groups], "<f4")[:, :, None]
        step = from_bytes(rows[:, 4 * groups:-suffix], "<f4")[:, :, None]
        return (lo + step * indices).reshape(len(rows), DIM)
    scale = from_bytes(rows[:, :-suffix], "<f2")[:, :, None]
    return (scale * (2 * indices - (2**bits - 1))).reshape(len(rows), DIM)


@dataclass
class Table:
    kind: str
    rows: np.ndarray

    @classmethod
    def build(cls, values, kind):
        return cls(kind, encode(values, kind))

    def vectors(self):
        return decode(self.rows, self.kind)


def packet(ids, user, tables):
    """One or two precompiled query channels. The header includes decoder IDs."""
    channels = len(tables)
    if channels not in (1, 2) or len(user) != channels:
        raise ValueError("channel count")
    kinds = [KINDS.index(table.kind) for table in tables]
    header = HEADER.pack(b"LMC1", len(ids), DIM, channels, kinds[0],
                         kinds[1] if channels == 2 else 255, 0, 0)
    query = np.asarray(user, dtype="<f4" if channels == 1 else "<f2").tobytes()
    return b"".join([header, np.asarray(ids, dtype="<u4").tobytes(), query,
                     *(table.rows[ids].tobytes() for table in tables)])


def score_packet(payload):
    magic, count, dim, channels, k0, k1, flags, aux = HEADER.unpack_from(payload)
    if magic != b"LMC1" or dim != DIM or channels not in (1, 2) or flags or aux:
        raise ValueError("unsupported packet")
    offset = HEADER.size
    ids = np.frombuffer(payload, dtype="<u4", count=count, offset=offset)
    offset += ids.nbytes
    q = np.frombuffer(payload, dtype="<f4" if channels == 1 else "<f2",
                      count=dim * channels, offset=offset).reshape(channels, dim)
    offset += q.nbytes
    scores = np.zeros(count, dtype=np.float64)
    for query, kind_id in zip(q, (k0, k1)):
        kind = KINDS[kind_id]
        n = count * row_bytes(kind)
        rows = np.frombuffer(payload, dtype=np.uint8, count=n, offset=offset).reshape(count, -1)
        scores += decode(rows, kind).astype(np.float64) @ query.astype(np.float64)
        offset += n
    if offset != len(payload):
        raise ValueError("packet length")
    return ids, scores
