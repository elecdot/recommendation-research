"""Audit the public raw locations against every user and interaction from the older Gowalla study."""

import gzip
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import CACHE, ROOT, array_hash, digest, save_arrays, save_json
from study import write_rows

SOURCE = CACHE / "sources/loc-gowalla_totalCheckins.txt.gz"
WORK = CACHE / "transfer"
RESULT = HERE / "results"
OLD = ROOT / "third_party/LightGCN-PyTorch/data/gowalla"
HASHES = {
    "user_list.txt": "5344c4d0deef610e1f148f23ad216a0db03b36f88834cd39a06786a672c5f5a1",
    "item_list.txt": "6b186f92890cc3f0c15a6dae5d6285f125a302bb8c5ea0cd9a16cf9c16347139",
    "train.txt": "7244696fdeb23911319cf7b689f2e15a3c4c92549c873a5677b44e3f13cc3e62",
    "test.txt": "099a2a73924e4b754dc6efd730d764f492321b53c38eb93298850c83acf57be3",
}
SHA = "c1c3e19effba649b6c89aeab3c1f9459fad88cfdc2b460fc70fd54e295d83ea0"


def mapping(k):
    rows = np.loadtxt(OLD / k, dtype=np.int64, skiprows=1)
    np.testing.assert_array_equal(np.sort(rows[:, 1]), np.arange(len(rows)))
    assert len(np.unique(rows[:, 0])) == len(rows)
    return rows[np.argsort(rows[:, 1]), 0]


def original():
    assert all(digest(OLD / k) == v for k, v in HASHES.items())
    us, venues = mapping("user_list.txt"), mapping("item_list.txt")
    assert len(us) == 29858 and len(venues) == 40981
    pairs = []
    for file in ("train.txt", "test.txt"):
        with (OLD / file).open() as stream:
            for line in stream:
                row = np.fromstring(line, dtype=np.int64, sep=" ")
                pairs.append((us[row[0]] << 32) + venues[row[1:]])
    keys = np.concatenate(pairs)
    assert len(np.unique(keys >> 32)) == len(us)
    return us, venues, np.unique(keys)


def raw():
    assert digest(SOURCE) == SHA
    records = 6442892  # The hashed raw file has two more complete lines than the SNAP web summary.
    keys = np.empty(records, np.int64)
    coords = np.empty((records, 2), float)
    times = np.empty(records, dtype="S20")
    with gzip.open(SOURCE, "rb") as stream:
        for i, line in enumerate(stream):
            a, b, c, d, e = line.split()
            u, j = int(a), int(e)
            assert 0 <= j < 2**32 and 0 <= u < 2**31
            keys[i] = u * 2**32 + j
            coords[i] = float(c), float(d)
            times[i] = b
    assert i + 1 == records
    return keys, coords, times


def audit():
    WORK.mkdir(parents=True, exist_ok=True)
    RESULT.mkdir(parents=True, exist_ok=True)
    users, items, pairs = original()
    keys, coordinates, times = raw()
    unique = np.unique(keys)
    absent = np.setdiff1d(pairs, unique, assume_unique=True)
    inventory = {
        "sha256": SHA,
        "bytes": SOURCE.stat().st_size,
        "previous": HASHES,
        "events": len(keys),
        "pairs": len(unique),
        "users": len(np.unique(keys >> 32)),
        "old_users": len(users),
        "old_items": len(items),
        "old_pairs": len(pairs),
        "missing_pairs": len(absent),
        "users_with_missing": len(np.unique(absent >> 32)),
    }
    print(inventory, flush=True)
    save_json(RESULT / "origin.json", inventory)
    if len(absent):
        raise RuntimeError("Previously released users not reliably mapped")
    keep = ~np.isin(keys >> 32, users)
    assert not np.intersect1d(keys[keep] >> 32, users).size
    ok = (
        np.isfinite(coordinates).all(axis=1)
        & (abs(coordinates[:, 0]) <= 90)
        & (abs(coordinates[:, 1]) <= 180)
    )
    bad = np.unique(keys[keep & ~ok] & 0xFFFFFFFF)
    assert not np.intersect1d(bad, keys[keep & ok] & 0xFFFFFFFF).size
    inventory.update(
        invalid_records=int((keep & ~ok).sum()),
        invalid_venues=len(bad),
        dropped_pairs=len(np.unique(keys[keep & ~ok])),
        before_validation=int(keep.sum()),
    )
    keep &= ok
    remaining = keys[keep]
    usercodes, uid = np.unique(remaining >> 32, return_inverse=True)
    venuecodes, vid = np.unique(remaining & 0xFFFFFFFF, return_inverse=True)
    assert not np.intersect1d(usercodes, users).size
    assert usercodes.min() >= 0
    order = np.lexsort((times[keep], remaining))
    sorted_keys = remaining[order]
    first = order[np.r_[True, np.diff(sorted_keys) != 0]]
    x = sparse.csr_matrix(
        (np.ones(len(first), np.float32), (uid[first], vid[first])),
        shape=(len(usercodes), len(venuecodes)),
    )
    assert x.nnz == len(first) and np.array_equal(x.indices, vid[first])
    coords = coordinates[keep][first]
    assert (
        np.all(np.isfinite(coords))
        and np.max(abs(coords), axis=0)[0] <= 90
        and np.max(abs(coords), axis=0)[1] <= 180
    )
    sparse.save_npz(WORK / "nonoverlap.npz", x)
    save_arrays(
        WORK / "pairs.npz",
        coordinates=coords,
        timestamp=times[keep][first],
        users=usercodes,
        items=venuecodes,
    )
    # Eligibility diagnostics only, no outcomes, scores or input-target split.
    pool = np.random.default_rng(258110).permutation(len(usercodes))
    d, rest = np.split(pool, [len(pool) // 4])
    degree = np.bincount(x[d].indices, minlength=x.shape[1])
    ties = np.random.default_rng(258111).permutation(len(degree))
    ranking = np.lexsort((ties, -degree))
    rows = []
    for n in (8000, 16000, 24000, 38048):
        if n > len(ranking) or degree[ranking[n - 1]] == 0:
            continue
        top = ranking[:n]
        lens = x[rest][:, top].getnnz(axis=1)
        low = (lens >= 2) & (lens <= 6)
        rows.append(
            {
                "items": n,
                "min_dict_count": int(degree[top].min()),
                "old_catalog_overlap": len(np.intersect1d(items, venuecodes[top])),
                "fit": int(low.sum()),
                "edges": int(lens[low].sum()),
                "eligible": int((lens >= 7).sum()),
                "eligible5": int((lens >= 5).sum()),
                "eligible10": int((lens >= 10).sum()),
                "eligible20": int((lens >= 20).sum()),
            }
        )
    write_rows(RESULT / "eligibility.csv", rows)
    inventory.update(
        {
            "nonoverlap_users": len(usercodes),
            "nonoverlap_items": len(venuecodes),
            "new_records": int(keep.sum()),
            "new_pairs": x.nnz,
            "ordered_users": array_hash(usercodes),
            "matrix": digest(WORK / "nonoverlap.npz"),
            "locations": digest(WORK / "pairs.npz"),
            "dictionary": len(d),
        }
    )
    save_json(RESULT / "origin.json", inventory)
    print(rows, flush=True)


if __name__ == "__main__":
    audit()
