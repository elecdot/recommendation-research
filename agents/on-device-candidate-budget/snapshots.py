"""Freeze global models and construct next-click queries at chronological origins."""
import argparse
from pathlib import Path
import json

import numpy as np
from scipy import sparse

from prepare import ART, DAY

# Dates refer to the start of each evaluation block in UTC.
WINDOWS = {
    "yoochoose": (21, 7, 24, ["2014-09-17", "2014-09-21"], [f"2014-09-{d}" for d in range(23,30)]),
    "retailrocket": (35, 10, 48, ["2015-08-28", "2015-09-03"], [f"2015-09-{d:02}" for d in range(8,17,2)]),
    "globo": (3, .35, 6, ["2017-10-07T12", "2017-10-09T12"],
              ["2017-10-11T06","2017-10-12T12","2017-10-13T18","2017-10-14T06","2017-10-15T12","2017-10-16T12"]),
}
HORIZON = 5
MAX_NEIGHBORS = 512
SENTINEL = 2**32 - 1


def folder(dataset, origin):
    return ART / "snapshots" / f"{dataset}-{origin}"


def put(path, name, data, dtype):
    np.asarray(data, dtype=dtype).tofile(path / f"{name}.bin")


def ranked_rows(matrix, popularity):
    """Store only observed successors. Cloud ranking below separately smooths with popularity."""
    matrices = []
    weights = []
    ends = [0]
    for i in range(matrix.shape[0]):
        a, b = matrix.indptr[i:i + 2]
        idx = matrix.indices[a:b]
        val = matrix.data[a:b]
        if len(idx):
            order = np.lexsort((idx, -popularity[idx], -val))[:MAX_NEIGHBORS]
            matrices.append(idx[order])
            weights.append(val[order])
            ends.append(ends[-1] + len(order))
        else:
            ends.append(ends[-1])
    return np.asarray(ends), np.concatenate(matrices), np.concatenate(weights)


def low_rank(matrix, rank=32):
    """Randomized SVD of log-counts, with column-frequency normalization."""
    m = matrix.astype(np.float32, copy=True)
    m.data = np.log1p(m.data)
    norms = np.asarray(m.power(2).sum(axis=0)).ravel()
    m.data *= np.maximum(norms, 1)[m.indices] ** -.25
    width = min(rank + 12, m.shape[1])
    omega = np.random.default_rng(397).standard_normal((m.shape[1], width), dtype=np.float32)
    y = m @ omega
    for _ in range(2):
        q, _ = np.linalg.qr(y, mode="reduced")
        y = m @ (m.T @ q)
    q, _ = np.linalg.qr(y, mode="reduced")
    projected = m.T @ q
    lambdas, basis = np.linalg.eigh(projected.T @ projected)
    basis = basis[:, ::-1][:, :rank]
    roots = np.maximum(lambdas[::-1][:rank], 1e-12) ** .25
    left = (q @ basis) * roots
    right = (projected @ basis) / roots
    # Global scale per table. It cancels when ranking by dot product.
    def quantize(table):
        scale = np.quantile(np.abs(table), .999)
        return np.rint(np.clip(table / max(scale, 1e-10), -1, 1) * 127).astype(np.int8)
    return left, right, quantize(left), quantize(right)


def session_knn(codes, train_ids, lengths, w, items, neighbors=200):
    """Single-click query: cosine similarity times session recency, then session votes."""
    n = len(lengths)
    incidence = sparse.coo_matrix((np.ones(len(codes), np.float32), (train_ids, codes)),
                                  shape=(n, items)).tocsr()
    incidence.data[:] = 1
    width = np.diff(incidence.indptr)
    last = np.cumsum(lengths)-1
    weights = np.where(width > 1, w[last] / np.sqrt(width), 0).astype(np.float32)
    posting = incidence.T.tocsr()
    for i in range(items):
        a, b = posting.indptr[i:i+2]
        ids = posting.indices[a:b]
        values = weights[ids]
        if len(ids)>neighbors:
            order = np.lexsort((ids, -w[last[ids]], -values))[:neighbors]
            posting.data[a:b] = 0
            posting.data[a+order] = values[order]
        else:
            posting.data[a:b] = values
    posting.eliminate_zeros()
    votes = (posting @ incidence).tocsr()
    votes.setdiag(0)
    votes.eliminate_zeros()
    return votes


def build(dataset, origin, destination=None, half_life=None):
    days, half, hours, _, _ = WINDOWS[dataset]
    if half_life is not None:
        half=half_life
    source = ART / dataset
    dest = folder(dataset, origin) if destination is None else destination
    dest.mkdir(parents=True, exist_ok=True)
    off, time, item, user = [np.load(source / f"{n}.npy", mmap_mode="r") for n in ("offsets", "time", "item", "user")]
    n = np.diff(off)
    start, end = time[off[:-1]], time[off[1:] - 1]
    cutoff = int(np.datetime64(origin, "ms").astype(np.int64))
    mask = np.repeat(start >= cutoff - days * DAY, n) & (time < cutoff)
    train_lengths = np.add.reduceat(mask.astype(np.int32), off[:-1])
    train = train_lengths > 0
    raw, codes = np.unique(item[mask], return_inverse=True)
    codes = codes.astype(np.int32)
    train_ids = np.repeat(np.arange(train.sum(), dtype=np.int32), train_lengths[train])
    w = np.exp2((time[mask] - cutoff) / (half * DAY)).astype(np.float32)
    pop = np.bincount(codes, weights=w, minlength=len(raw)).astype(np.float32)
    shape = (len(raw), len(raw))
    direct = sparse.csr_matrix(shape, dtype=np.float32)
    future = direct.copy()
    for lag in range(1, 6):
        valid = train_ids[lag:] == train_ids[:-lag]
        pairs = (codes[:-lag][valid], codes[lag:][valid])
        counts = sparse.coo_matrix((w[lag:][valid], pairs), shape=shape).tocsr()
        if lag<5:
            direct += counts / np.float32(lag)
        if lag>1:
            future += counts
    shared = direct + direct.T
    shared.setdiag(direct.diagonal())
    shared.eliminate_zeros()
    put(dest, "raw", raw, "<u4")
    put(dest, "pop", pop, "<f4")
    knn = session_knn(codes, train_ids, train_lengths[train], w, len(raw))
    matrices = [("direct", direct), ("shared", shared), ("future", future), ("knn", knn)]
    train_starts = np.r_[0, np.cumsum(train_lengths[train])[:-1]]
    for age in range(1, HORIZON + 1):
        roots = train_starts[train_lengths[train] > age]
        pair = codes[roots], codes[roots+age]
        matrices.append((f"age{age}", sparse.coo_matrix((w[roots+age],pair),shape=shape).tocsr()))
    for tag, matrix in matrices:
        ptr, ix, values = ranked_rows(matrix, pop)
        put(dest, tag + "_ptr", ptr, "<i4")
        put(dest, tag + "_ix", ix, "<i4")
        put(dest, tag + "_val", values, "<f4")
    left, right, li, ri = low_rank(direct)
    for name, values, dtype in [("left", li, "i1"), ("right", ri, "i1"),
                               ("left_f32", left, "<f4"), ("right_f32", right, "<f4")]:
        put(dest, name, values, dtype)

    block_end = cutoff + hours * DAY // 24
    eval_mask = (start >= cutoff) & (start < block_end) & (n >= 2)
    ids = np.flatnonzero(eval_mask)
    # One refresh after the first click. Every following event up to the fixed horizon is a target.
    # Save event time and raw IDs. No test item can enter a training row.
    index = np.arange(HORIZON + 1)
    positions = np.minimum(off[ids, None] + index, off[ids + 1, None] - 1)
    lens = ((index < n[ids, None]) & (time[positions] < block_end)).sum(axis=1)
    eligible = lens >= 2
    ids, lens, positions = ids[eligible], lens[eligible], positions[eligible]
    # Pad with the last observable event so the replay input contains no censored future data.
    positions = np.minimum(positions, off[ids, None] + lens[:, None] - 1)
    np.savez(dest / "queries.npz", session=ids, user=user[ids], length=lens, item=item[positions],
             time=time[positions])
    info = dict(dataset=dataset, origin=origin, train_days=days, decay_half_days=half, eval_hours=hours,
                train_sessions=int(train.sum()), train_events=len(codes), train_items=len(raw),
                eval_sessions=len(ids), targets=int((lens-1).sum()), max_lag=4, embedding_dim=left.shape[1],
                min_train_ms=int(time[mask].min()), max_train_ms=int(time[mask].max()),
                min_query_ms=int(start[ids].min()), max_target_ms=int(time[positions].max()))
    (dest / "model.json").write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=WINDOWS)
    p.add_argument("split", choices=["dev", "confirm"])
    args = p.parse_args()
    for date in WINDOWS[args.dataset][3 if args.split == "dev" else 4]:
        build(args.dataset, date)
