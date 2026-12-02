"""Serialized scoring artifacts for compiled, codebook and four-depth challengers."""

from dataclasses import dataclass
import numpy as np
from scipy.cluster.vq import vq
import torch

from codec import DIM, HEADER, KINDS, byte_view, decode, from_bytes, pack_indices, row_bytes, unpack_indices
from ranking import dot_at


def f8_bytes(values):
    return torch.from_numpy(np.ascontiguousarray(values)).to(torch.float8_e4m3fn).view(torch.uint8).numpy()


def f8_values(values):
    return torch.from_numpy(np.ascontiguousarray(values).copy()).view(torch.float8_e4m3fn).float().numpy()


def shape_for(layout):
    mode, a, b, stages = layout
    if mode in (0, 4):
        kinds = [KINDS[a]] if b == 255 else [KINDS[a], KINDS[b]]
        return 256, sum(map(row_bytes, kinds)), 0
    if mode == 1:
        return 4*a, 4 + (a*b)//8, 0
    if mode == 2:
        # a subspaces, b bytes per centroid coordinate, 16 centroids per subspace
        return 256, stages*a//2, stages*16*DIM*b
    if mode == 3:
        return 256, 4*(a//8 + (2 if a == 32 else 4)), 0
    raise ValueError(layout)


def vectors(layout, queries, rows, book):
    mode, a, b, stages = layout
    if mode in (0, 4):
        kinds = [KINDS[a]] if b == 255 else [KINDS[a], KINDS[b]]
        nq = len(kinds)
        q = from_bytes(queries, "<f4" if nq == 1 else "<f2").reshape(len(queries), nq, DIM)
        off, items = 0, []
        route = None
        for j, kind in enumerate(kinds):
            width = row_bytes(kind)
            part = rows[:, off:off+width]
            if mode == 4 and j == 1:
                part = part.copy()
                tag = 3 if kind.startswith("rb") else 1
                route = (part[:, tag] & 128) != 0
                part[:, tag] &= 127
            items.append(decode(part, kind))
            off += width
        if mode == 4:
            items[0] += np.where(route[:,None], 0, items[1])
            items[1] = np.where(route[:,None], items[1], 0)
        return [q[:, k] for k in range(nq)], items
    if mode == 1:
        q = from_bytes(queries, "<f4")
        scale = from_bytes(rows[:, :4], "<f4")
        if b == 8:
            item = np.ascontiguousarray(rows[:, 4:]).view(np.int8).astype(np.float32)*scale
        else:
            item = (2*unpack_indices(rows[:, 4:], 4).astype(np.float32)-15)*scale
        return [q], [item]
    if mode == 2:
        q = from_bytes(queries, "<f4")
        centers = np.frombuffer(book, dtype="<f2" if b == 2 else "<f4").reshape(stages, a, 16, DIM//a)
        item = np.zeros((len(rows), a, DIM//a), dtype=np.float32)
        for s in range(stages):
            idx = unpack_indices(rows[:, s*a//2:(s+1)*a//2], 4)
            item += centers[s, np.arange(a)[None,:], idx]
        return [q], [item.reshape(len(rows), DIM)]
    dim = a
    q = (from_bytes(queries, "<f2") if dim == 32 else f8_values(queries)).reshape(len(queries), 4, dim)
    block = rows.reshape(len(rows), 4, -1)
    items = []
    for j in range(4):
        width = 2 if dim == 32 else 4
        scale = from_bytes(block[:, j, :width], "<f2" if dim == 32 else "<f4")
        bits = unpack_indices(block[:, j, width:], 1)
        items.append(np.where(bits, scale, -scale))
    return [q[:, j] for j in range(4)], items


@dataclass
class Portable:
    layout: tuple
    queries: np.ndarray
    rows: np.ndarray
    book: bytes = b""

    def __post_init__(self):
        q, r, b = shape_for(self.layout)
        assert self.queries.shape[1] == q and self.rows.shape[1] == r and len(self.book) == b

    def block(self, user, ids):
        mode, a, b, stages = self.layout
        header = HEADER.pack(b"LMX1", len(ids), DIM, mode, a, b, stages, len(self.book))
        return b"".join((header, np.asarray(ids, dtype="<u4").tobytes(), self.queries[user].tobytes(),
                         self.book, self.rows[ids].tobytes()))

    def score(self, view, check=True):
        u, items = vectors(self.layout, self.queries[view.users], self.rows, self.book)
        scores = sum(dot_at(q, table, view.ids) for q, table in zip(u, items))
        row = len(view.users)//2
        blob = self.block(view.users[row], view.ids[row])
        if check:
            ids, native = score_block(blob)
            np.testing.assert_array_equal(ids, view.ids[row])
            np.testing.assert_allclose(native, scores[row], atol=5e-5, rtol=2e-5)
        return scores, len(blob)

    def save(self, path):
        np.savez(path, layout=np.array(self.layout), queries=self.queries, rows=self.rows,
                 book=np.frombuffer(self.book, dtype=np.uint8))

    @classmethod
    def load(cls, path):
        with np.load(path) as z:
            return cls(tuple(z["layout"].tolist()), z["queries"], z["rows"], z["book"].tobytes())


def score_block(blob):
    magic, count, dim, mode, a, b, stages, nbook = HEADER.unpack_from(blob)
    if magic != b"LMX1" or dim != DIM:
        raise ValueError("unsupported scoring block")
    layout = mode, a, b, stages
    nq, nr, nb = shape_for(layout)
    if nb != nbook or len(blob) != HEADER.size + 4*count + nq + nb + count*nr:
        raise ValueError("scoring block length")
    ids = np.frombuffer(blob, dtype="<u4", count=count, offset=HEADER.size)
    off = HEADER.size + ids.nbytes
    q = np.frombuffer(blob, np.uint8, count=nq, offset=off).reshape(1, -1)
    off += nq
    book = blob[off:off+nb]
    raw = np.frombuffer(blob, np.uint8, offset=off+nb).reshape(count, nr)
    queries, items = vectors(layout, q, raw, book)
    return ids, sum(item.astype(float) @ user[0].astype(float) for item, user in zip(items, queries))


def from_builder(builder, spec, coeff):
    up, ud, _, _ = builder.space(spec.rotate)
    weight = np.asarray(coeff, dtype=np.float32)[builder.model.groups]
    tables = [t[0] for t in builder.materialize(spec)]
    q = np.stack([weight[:, 2*j, None]*up + weight[:, 2*j+1, None]*ud for j in range(len(tables))], axis=1)
    kinds = [KINDS.index(t.kind) for t in tables]
    layout = (0, kinds[0], 255 if len(kinds)==1 else kinds[1], 1)
    return Portable(layout, byte_view(q, "<f4" if len(tables)==1 else "<f2"), np.concatenate([t.rows for t in tables], axis=1))


def low_rank_code(user, item, rate):
    dim, bits = (40, 4) if rate == 24 else (44, 8)
    x = item[:, :dim].copy()
    if bits == 4:
        scale = np.sqrt(np.mean(x*x, axis=1, keepdims=True)) * 0.16
        for _ in range(6):
            idx = np.rint((x/np.maximum(scale, 1e-20)+15)/2).clip(0,15)
            q = 2*idx-15
            scale = (x*q).sum(axis=1, keepdims=True)/(q*q).sum(axis=1, keepdims=True)
        code = pack_indices(np.rint((x/np.maximum(scale,1e-20)+15)/2).clip(0,15), 4)
    else:
        scale = np.max(abs(x), axis=1, keepdims=True)/127
        code = np.rint(x / np.maximum(scale,1e-20)).clip(-127,127).astype(np.int8).view(np.uint8)
    return Portable((1,dim,bits,1), byte_view(user[:, :dim], "<f4"), np.hstack((byte_view(scale,"<f4"),code)))


def product_code(user, item, rate, groups, seed=409):
    """Train only on catalog vectors. Charge centroid bytes afresh for each block."""
    width = DIM//groups
    dtype = "<f2" if groups == 32 else "<f4"
    stages = rate//24
    rng = np.random.default_rng(seed)
    sample = rng.choice(len(item), min(len(item), 8192), replace=False)
    residue = item.reshape(-1, groups, width).copy()
    books, codes = [], []
    for _ in range(stages):
        book = np.empty((groups,16,width), dtype=dtype)
        assignment = np.empty((len(item), groups), dtype=np.uint8)
        for j in range(groups):
            x = np.ascontiguousarray(residue[sample,j])
            centers = x[rng.choice(len(x), 16, replace=False)].copy()
            for _ in range(12):
                tags = vq(x, centers, check_finite=False)[0]
                n = np.bincount(tags, minlength=16)
                for d in range(width):
                    value = np.bincount(tags, weights=x[:,d], minlength=16)
                    centers[:,d] = np.divide(value, n, out=centers[:,d].copy(), where=n>0)
            book[j] = centers
            centers = book[j].astype(np.float32)
            tags = vq(np.ascontiguousarray(residue[:,j]), centers, check_finite=False)[0]
            assignment[:,j] = tags
            residue[:,j] -= centers[tags]
        books.append(book.tobytes())
        codes.append(pack_indices(assignment, 4))
    return Portable((2,groups,np.dtype(dtype).itemsize,stages), byte_view(user,"<f4"), np.hstack(codes), b"".join(books))
