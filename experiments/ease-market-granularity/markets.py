"""Simulate the product of fixed-margin bipartite graphs, one block per market."""

import ctypes
import os
import subprocess
from functools import cache
from itertools import combinations, product

import numpy as np
from common import CACHE, HERE, digest, new_fold
from margins import check_margins, realize
from scipy import sparse

CHECKPOINTS = (16, 64, 128, 256, 512)


def seed_for(*parts):
    return int(np.random.SeedSequence([121212, *parts]).generate_state(1, np.uint64)[0])


@cache
def kernel():
    source = HERE / "trade.cpp"
    dest = CACHE / f"curveball-{digest(source)[:16]}.so"
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(f".{os.getpid()}.so")
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(source), "-o", str(tmp)],
            check=True,
        )
        tmp.replace(dest)
    func = ctypes.CDLL(str(dest)).trade
    func.argtypes = [
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_void_p,
        ctypes.c_uint64,
        ctypes.c_int64,
    ]
    func.restype = ctypes.c_int64
    return func


def advance(block, seed, length):
    """Advance a CSR matrix in place, including unsuccessful attempts."""
    assert block.has_canonical_format and block.indices.dtype == block.indptr.dtype == np.int32
    assert block.indices.flags.c_contiguous and block.indptr.flags.c_contiguous
    if block.shape[0] < 2:
        return 0, 0
    steps = int(length * block.shape[0])
    changes = kernel()(
        block.shape[0], block.indptr.ctypes.data, block.indices.ctypes.data, seed, steps
    )
    # Independent of scipy's cached has_canonical_format flag.
    non_starts = np.ones(block.nnz, bool)
    non_starts[block.indptr[:-1]] = False
    assert np.all(np.diff(block.indices)[non_starts[1:]] > 0) and np.all(block.indices >= 0)
    return steps, changes


def by_market(x, market):
    """Return each user's exact market profile. Unknown items have their own shared column."""
    assert len(market) == x.shape[1] and market.min() >= -1
    labels = market + 1
    membership = sparse.csr_matrix(
        (np.ones(len(labels), np.int32), (np.arange(len(labels)), labels)),
        shape=(len(labels), int(labels.max()) + 1),
    )
    return (x @ membership).tocsr().astype(np.int32)


def randomize(graph, market, seed, length, *, start="margins", history=None):
    """All draws from a margins start depend only on block margins and mask sizes.

    Degree-zero rows/columns are structurally fixed. Segments use independent
    seeds so requesting only the final length gives exactly the same trajectory.
    """
    if length not in CHECKPOINTS or start not in ("observed", "margins"):
        raise ValueError((start, length))
    profiles = by_market(graph, market).tocsc()
    histories = by_market(history, market).tocsc() if history is not None else None
    freq = graph.getnnz(axis=0)
    graph_csc = graph.tocsc() if start == "observed" else None
    locations, choices, records = [], [], []
    for label in np.unique(market[freq > 0]):
        group = int(label) + 1
        sl = slice(profiles.indptr[group], profiles.indptr[group + 1])
        active = profiles.indices[sl]
        sizes = profiles.data[sl]
        cols = np.flatnonzero((market == label) & (freq > 0))
        if start == "observed":
            block = graph_csc[:, cols].tocsr()[active]
            block.sort_indices()
        else:
            block = realize(sizes, freq[cols], seed_for(seed, group, 0))
        attempts, changed, previous = 0, 0, 0
        for t in CHECKPOINTS:
            steps, moves = advance(block, seed_for(seed, group, t), t - previous)
            attempts += steps
            changed += moves
            previous = t
            if t == length:
                break
        check_margins(block, sizes, freq[cols])
        locations.append((np.repeat(active, sizes), cols[block.indices]))
        records.append(
            {
                "market": int(label),
                "users": len(active),
                "items": len(cols),
                "edges": int(block.nnz),
                "attempts": attempts,
                "changed": changed,
            }
        )
        if histories is not None:
            counts = histories[:, group].toarray().ravel()[active]
            rng = np.random.default_rng(seed_for(seed, group, 1))
            mask = np.zeros(block.nnz, bool)
            for i in np.flatnonzero(counts):
                mask[block.indptr[i] + rng.choice(sizes[i], counts[i], replace=False)] = True
            choices.append(mask)
    users = np.concatenate([entry[0] for entry in locations])
    items = np.concatenate([entry[1] for entry in locations])
    values = np.ones(len(users), np.float32)
    y = sparse.csr_matrix((values, (users, items)), shape=graph.shape)
    check_margins(y, graph.getnnz(axis=1), freq)
    assert (by_market(y, market) != profiles).nnz == 0
    if history is None:
        return y, records
    mask = np.concatenate(choices)
    h = sparse.csr_matrix((values[mask], (users[mask], items[mask])), shape=graph.shape)
    target = (y - h).tocsr()
    target.sort_indices()
    assert (by_market(h, market) != histories).nnz == 0
    assert (by_market(target, market) != profiles - histories).nnz == 0
    return new_fold(h, target), records


def exact_check():
    """Compare the compiled transition with uniform exclusive allocations on all 12 states."""
    states = [
        rows
        for rows in product(*(combinations(range(4), d) for d in (2, 2, 3)))
        if [sum(j in row for row in rows) for j in range(4)] == [2, 2, 2, 1]
    ]
    assert len(states) == 12
    transitions = np.zeros((12, 12))
    for i, rows in enumerate(states):
        for a, b in combinations(range(3), 2):
            left, right = set(rows[a]), set(rows[b])
            pool = left ^ right
            allocations = list(combinations(sorted(pool), len(left - right)))
            for sample in allocations:
                other = list(rows)
                other[a] = tuple(sorted((left & right) | set(sample)))
                other[b] = tuple(sorted((left & right) | (pool - set(sample))))
                transitions[i, states.index(tuple(other))] += 1 / (3 * len(allocations))
    np.testing.assert_allclose(transitions, transitions.T)
    np.testing.assert_allclose(transitions.sum(1), 1)
    assert np.all(np.linalg.matrix_power(transitions, 6) > 0)
    # Check one-step probabilities against the actual binary on every small state.
    trials = 12000
    observed = np.zeros_like(transitions)
    for i, rows in enumerate(states):
        items = np.array(sum(rows, ()), np.int32)
        offsets = np.array([0, 2, 4, 7], np.int32)
        for s in range(trials):
            a = items.copy()
            kernel()(3, offsets.ctypes.data, a.ctypes.data, s + i * trials, 1)
            j = states.index((tuple(a[:2]), tuple(a[2:4]), tuple(a[4:])))
            observed[i, j] += 1
    assert np.all(observed[transitions == 0] == 0)
    assert np.max(np.abs(observed / trials - transitions)) < 0.02
    x = sparse.csr_matrix(
        [[1, 1, 0, 0, 1, 0], [1, 0, 1, 0, 0, 1], [0, 1, 1, 1, 0, 0]], dtype=np.float32
    )
    codes = np.array([-1, -1, -1, -1, 0, 1])
    for initial in ("observed", "margins"):
        y, _ = randomize(x, codes, 15, 16, start=initial)
        assert (x[:, 4:] != y[:, 4:]).nnz == 0
        h = x.copy()
        h.data[:] = 0
        h.data[h.indptr[:-1]] = 1
        h.eliminate_zeros()
        fold, _ = randomize(x, codes, 15, 16, start=initial, history=h)
        assert (fold.h + fold.y != y).nnz == 0
    print(
        "12-state transition check, max absolute error",
        np.max(np.abs(observed / trials - transitions)),
    )


if __name__ == "__main__":
    exact_check()
