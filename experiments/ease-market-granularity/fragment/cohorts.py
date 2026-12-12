"""Hold item degrees and evaluation eligibility exactly fixed across context-length changes."""

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import CACHE, OUT, array_hash, digest, load, save_arrays, save_json
from geo_cohorts import partition
from margins import digest_matrix
from study import write_rows

WORK = CACHE / "fragment"
RESULT = HERE / "results"
COUNTS = np.array([4, 221, 1731, 1823, 1812, 1566, 1335, 1205, 1171, 1025, 939, 878])
OLD = np.array([2, 21, 2035, 1900, 1622, 1566, 1335, 1205, 1171, 1025, 939, 889])
LENGTH = np.arange(18, 30)
ARMS = ("intact", "fragmented", "expected")
BLOCKS = tuple(range(1, 7))


def graphkey(x):
    assert np.all(x.data == 1) and x.has_canonical_format
    return digest_matrix(x)


def allocate():
    raw, items, dictionary, rest, old = partition("fsq")
    prior = load(OUT / "fsq/split.json")
    assert (
        array_hash(items) == prior["catalog_sha256"]
        and array_hash(dictionary) == prior["dictionary_sha256"]
    )
    for k, v in old.items():
        assert array_hash(rest[v].astype("<i8")) == prior["groups"][k]["positions_sha256"]
    d = raw.getnnz(axis=1)
    np.testing.assert_array_equal(np.bincount(d[old["train"]])[18:], OLD)
    weight = np.stack((np.ones_like(LENGTH), LENGTH, LENGTH * (LENGTH - 1)))
    np.testing.assert_array_equal(weight @ COUNTS, weight @ OLD)
    assert np.abs(COUNTS - OLD).sum() == 784
    eligible = np.ones(len(rest), bool)
    used = np.concatenate(list(old.values()))
    eligible[used] = False
    selected = []
    avail = []
    for k, n in zip(LENGTH, COUNTS):
        cells = np.flatnonzero(eligible & (d == k))
        assert len(cells) >= n
        avail.append(len(cells))
        selected.extend(np.random.default_rng(116801 + int(k)).permutation(cells)[:n])
    train = np.random.default_rng(116842).permutation(selected)
    query = np.random.default_rng(116901).permutation(
        np.flatnonzero(eligible & (d >= 10) & (d <= 16))
    )
    union = np.r_[dictionary, rest[used], rest[train], rest[query]]
    assert len(train) == 13710 and len(query) == 34895 and len(np.unique(union)) == len(union)
    summary = {
        "prior": digest(OUT / "fsq/split.json"),
        "catalog": array_hash(items),
        "training": array_hash(rest[train].astype("<i8")),
        "query": array_hash(rest[query].astype("<i8")),
        "counts": COUNTS.tolist(),
        "available": avail,
        "training_users": len(train),
        "query_users": len(query),
        "distinct_with_old": len(union),
    }
    return raw, train, query, rest, summary


def fragment(x, block):
    rng = np.random.default_rng(116860 + block)
    indices = []
    sizes = []
    for a, b in zip(x.indptr[:-1], x.indptr[1:]):
        parts = np.array_split(rng.permutation(x.indices[a:b]), 6)
        sizes.extend(len(v) for v in parts)
        indices.extend(parts)
    ptr = np.r_[0, np.cumsum(sizes)]
    y = sparse.csr_matrix(
        (np.ones(x.nnz, np.float32), np.concatenate(indices), ptr),
        shape=(6 * x.shape[0], x.shape[1]),
    )
    y.sort_indices()
    np.testing.assert_array_equal(y.getnnz(axis=0), x.getnnz(axis=0))
    collapse = sparse.csr_matrix(
        (np.ones(len(sizes)), (np.arange(len(sizes)) // 6, np.arange(len(sizes)))),
        shape=(x.shape[0], len(sizes)),
    )
    assert (collapse @ y != x).nnz == 0 and min(sizes) == 3 and max(sizes) == 5
    return y


def survival(length):
    q, r = np.divmod(length, 6)
    return (6 * q * (q - 1) + 2 * r * q) / (length * (length - 1))


def query_data(events, query, rest, label, n_test=12000):
    seed, offset, n = {
        "screen": (116911, 0, 1024),
        "validation": (116912, 1024, 2048),
        "test": (116913, 3072, n_test),
    }[label]
    rng = np.random.default_rng(seed)
    positions = query[offset : offset + n]
    profiles = events[positions].tocsr()
    assert len(positions) == n
    ids = np.stack(
        [
            rng.choice(profiles.indices[i:j], size=6, replace=False)
            for i, j in zip(profiles.indptr[:-1], profiles.indptr[1:])
        ]
    )
    mask = rows(ids, profiles.shape[1])
    target = profiles.astype(np.float32)
    target.data.fill(1)
    target = (target - mask).tocsr()
    target.sort_indices()
    assert target.nnz == profiles.nnz - 6 * n and target.getnnz(axis=1).min() >= 4
    save_arrays(
        WORK / f"{label}.npz", ids=ids.astype(np.int32), target=target.indices, offset=target.indptr
    )
    return {
        "role": label,
        "seed": seed,
        "n": n,
        "users": array_hash(rest[positions].astype("<i8")),
        "history": array_hash(ids.astype(np.int32)),
        "target": graphkey(target),
        "n_targets": target.nnz,
        "storage": digest(WORK / f"{label}.npz"),
    }


def rows(ids, n):
    count, depth = ids.shape
    h = sparse.csr_matrix(
        (np.ones(ids.size, np.float32), ids.ravel(), np.arange(count + 1) * depth), shape=(count, n)
    )
    h.sort_indices()
    assert h.has_canonical_format
    return h


@dataclass
class Sample:
    ids: np.ndarray
    y: sparse.csr_matrix
    excluded: sparse.csr_matrix

    def generate(self, depth, start=0, stop=None):
        ids = self.ids[start:stop]
        for j in range(0, 6, depth):
            yield rows(ids[:, j : j + depth], self.y.shape[1])

    def labels(self, start, stop):
        y = self.y[start:stop].toarray().astype(np.int8)
        y[self.excluded[start:stop].nonzero()] = -2
        return y


def sample(label):
    if label == "test":
        meta = load(RESULT / "test.json")
        assert meta["lock"] == digest(RESULT / "lock.json")
    else:
        meta = load(RESULT / "split.json")[label]
    path = WORK / f"{label}.npz"
    assert digest(path) == meta["storage"]
    with np.load(path) as data:
        h, t, p = data["ids"], data["target"], data["offset"]
    y = sparse.csr_matrix((np.ones(len(t), np.float32), t, p), shape=(len(h), 38048))
    assert array_hash(h) == meta["history"] and graphkey(y) == meta["target"]
    mask = rows(h, 38048)
    assert not mask.multiply(y).nnz
    return Sample(h, y, mask)


def training(block, arm):
    if block == 0:
        assert arm == "intact"
        key = "0-intact"
    else:
        key = f"{block}-" + ("intact" if arm == "expected" else arm)
    x = sparse.load_npz(WORK / f"{key}.npz").tocsr()
    assert graphkey(x) == load(RESULT / "split.json")["graphs"][key]
    return x


def prepare():
    assert not (RESULT / "test.json").exists() and not (WORK / "test.npz").exists()
    raw, train, query, rest, summary = allocate()
    WORK.mkdir(parents=True, exist_ok=True)
    RESULT.mkdir(parents=True, exist_ok=True)
    data = raw[train].astype(np.float32)
    data.data.fill(1)
    assert data.nnz == 325096
    summary["graphs"] = {}
    ids = np.arange(len(train))
    cases = [(0, "intact", data)]
    for block, part in enumerate(np.split(ids, 6), 1):
        intact = data[part].tocsr()
        reduced = fragment(intact, block)
        cases.extend([(block, "intact", intact), (block, "fragmented", reduced)])
        l = intact.getnnz(axis=1)
        lengths = reduced.getnnz(axis=1)
        np.testing.assert_allclose(
            survival(l) @ (l * (l - 1)), np.sum(lengths * (lengths - 1)), rtol=1e-12
        )
    totals = []
    for block, kind, x in cases:
        key = f"{block}-{kind}"
        sparse.save_npz(WORK / f"{key}.npz", x)
        d = x.getnnz(axis=0)
        lengths = x.getnnz(axis=1)
        summary["graphs"][key] = graphkey(x)
        totals.append(
            {
                "block": block,
                "kind": kind,
                "people": 13710 if block == 0 else 2285,
                "rows": x.shape[0],
                "edges": x.nnz,
                "warm": int((d > 0).sum()),
                "pairs": int(lengths @ (lengths - 1)),
                "degree_sha256": array_hash(d),
            }
        )
    assert len({r["degree_sha256"] for r in totals}) == 7
    for label in ("screen", "validation"):
        summary[label] = query_data(raw, query, rest, label)
    summary["proposed_test_users"] = array_hash(rest[query[3072:15072]].astype("<i8"))
    summary["proposed_unused_users"] = array_hash(rest[query[15072:]].astype("<i8"))
    summary["implementation"] = digest(Path(__file__))
    write_rows(RESULT / "graphs.csv", totals)
    save_json(RESULT / "split.json", summary)
    print(totals[0], totals[1], totals[2], summary["validation"], flush=True)


if __name__ == "__main__":
    prepare()
