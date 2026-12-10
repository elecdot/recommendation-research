"""Build binary profile-completion splits from the checked public sources."""

import argparse
import json
import os
from array import array
from hashlib import file_digest, sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ART = Path(os.environ.get("EASE_ARTIFACT_DIR", ROOT / "artifacts/ease-negative-weights")).resolve()
RESULTS = Path(os.environ.get("EASE_RESULTS_DIR", HERE / "results")).resolve()
DIGESTS = {
    "ml-1m.zip": "a6898adb50b9ca05aa231689da44c217cb524e7ebd39d264c56e2832f2c54e20",
    "ml-20m.zip": "96f243c338a8665f6bcc89c53edf6ee39162a846940de6b7c8c48aeada765ff3",
    "train.txt": "1e9568725a9e833d0ac3bae01c94cd95367f73b3bb6104fd26b5f65ea5054093",
    "test.txt": "9cd9b37926cd1447a06625ffa7914527573fb097c10cb0bbdb1d1b8ded3742fe",
}


def graph_source_file(dataset, filename):
    checkout = ROOT / "third_party/LightGCN-PyTorch/data" / dataset / filename
    if checkout.is_file():
        return checkout
    return ART / "lightgcn-source" / dataset / filename


def verify(path):
    with path.open("rb") as f:
        digest = file_digest(f, "sha256").hexdigest()
    if digest != DIGESTS[path.name]:
        raise ValueError(f"{path} has unexpected SHA-256 {digest}")


def record_splits():
    records = {}
    for name in ("ml-1m", "ml-20m", "beer", "yelp"):
        records[name] = json.loads((ART / name / "split.json").read_text())
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "splits.json").write_text(json.dumps(records, indent=2, sort_keys=True) + "\n")


def matrix(users, items):
    result = sparse.csr_matrix((np.ones(len(users), np.float32), (users, items)))
    assert np.all(result.data == 1)
    result.sort_indices()
    return result


def movielens(name):
    path = ART / f"{name}.zip"
    verify(path)
    large = name == "ml-20m"
    users, items = array("i"), array("i")
    separator = b"," if large else b"::"
    filename = "ratings.csv" if large else "ratings.dat"
    with ZipFile(path) as archive, archive.open(f"{name}/{filename}") as f:
        if large:
            next(f)
        for line in f:
            user, item, rating, _ = line.split(separator)
            if float(rating) > 3.5:
                users.append(int(user))
                items.append(int(item))
    x = matrix(users, items)
    eligible = np.flatnonzero(np.diff(x.indptr) >= 5)
    if large:
        assert len(eligible) == 136677 and x[eligible].nnz == 9990682
    n = 10000 if large else 800
    perm = np.random.RandomState(98765).permutation(eligible)
    fit, val, test = perm[: -2 * n], np.sort(perm[-2 * n : -n]), np.sort(perm[-n:])
    catalog = np.flatnonzero(x[fit].getnnz(axis=0))
    return x[:, catalog].tocsr(), catalog, fit, val, test


def yelp():
    users, items = array("i"), array("i")
    for name in ["train.txt", "test.txt"]:
        path = graph_source_file("yelp2018", name)
        verify(path)
        with path.open("rb") as f:
            for line in f:
                user, *profile = map(int, line.split())
                users.extend([user] * len(profile))
                items.extend(profile)
    x = matrix(users, items)
    length = np.diff(x.indptr)
    # Match the upstream sort of string session IDs before its seeded shuffle.
    eligible = sorted(np.flatnonzero(length >= 30), key=lambda user: f"{user}_1")
    perm = np.random.RandomState(12345).permutation(eligible)
    mask = np.arange(len(perm)) % 4 == 0
    fit = np.flatnonzero((length > 0) & (length < 30))
    assert (x.shape, x.nnz, x[fit].nnz) == ((31668, 38048), 1561406, 325096)
    return x, np.arange(x.shape[1]), fit, np.sort(perm[mask]), np.sort(perm[~mask])


def fold(users, x):
    profiles = x[users].tocsr()
    keep = np.diff(profiles.indptr) >= 5
    users, profiles = users[keep], profiles[keep]
    target = profiles.copy()
    target.data.fill(0)
    rng = np.random.RandomState(98765)
    for start, end in zip(profiles.indptr[:-1], profiles.indptr[1:]):
        size = end - start
        count = size // 5
        target.data[start + rng.choice(size, count, replace=False)] = 1
    target.eliminate_zeros()
    return users, (profiles - target).tocsr(), target


def limited(x, maximum):
    rng = np.random.default_rng(24137)
    result = x.copy()
    for start, end in zip(result.indptr[:-1], result.indptr[1:]):
        if end - start > maximum:
            keep = rng.choice(end - start, maximum, replace=False)
            result.data[start:end] = 0
            result.data[start + keep] = 1
    result.eliminate_zeros()
    return result


def whole_users(x, edges):
    order = np.random.default_rng(68107).permutation(x.shape[0])
    counts = np.cumsum(np.diff(x.indptr)[order])
    stop = int(np.searchsorted(counts, edges))
    result = x[order[: stop + 1]].copy()
    # Include a uniform subset of the last profile to match the budget exactly.
    excess = int(counts[stop] - edges)
    start, end = result.indptr[-2:]
    result.data[start + np.random.default_rng(7821).choice(end - start, excess, False)] = 0
    result.eliminate_zeros()
    assert result.nnz == edges
    return result


def prepare(name):
    x, ids, fit, val, test = movielens(name)
    assert not set(fit).intersection(val) and not set(fit).intersection(test)
    assert not set(val).intersection(test)
    folder = ART / name
    folder.mkdir(parents=True, exist_ok=True)
    train = x[fit].tocsr()
    fits = {"full": train}
    if name == "ml-1m":
        fits["cap8"] = limited(train, 8)
        fits["matched"] = whole_users(train, fits["cap8"].nnz)
    # Random catalog order gives tied scores a fixed, frequency-independent key.
    columns = np.random.default_rng(130319).permutation(len(ids))
    np.save(folder / "item-ids.npy", ids[columns])
    stats = {"source": name, "items": len(ids), "fit_users": len(fit)}
    for tag, graph in fits.items():
        graph = graph[:, columns].tocsr()
        graph.sort_indices()
        sparse.save_npz(folder / f"fit-{tag}.npz", graph)
        stats[tag] = {
            "profiles": graph.shape[0],
            "events": graph.nnz,
            "warm_items": int(np.count_nonzero(graph.getnnz(axis=0))),
        }
    for label, users in [("val", val), ("test", test)]:
        users, h, y = fold(users, x)
        assert h.multiply(y).nnz == 0 and np.all(y.getnnz(axis=1) > 0)
        np.save(folder / f"{label}-ids.npy", users)
        for kind, graph in [("history", h), ("target", y)]:
            graph = graph[:, columns].tocsr()
            graph.sort_indices()
            sparse.save_npz(folder / f"{label}-{kind}.npz", graph)
            stats[f"{label}_{kind}"] = graph.nnz
        stats[f"{label}_users"] = len(users)
        stats[f"{label}_ids_sha256"] = sha256(users.astype("<i8").tobytes()).hexdigest()
    (folder / "split.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset", choices=["ml-1m", "ml-20m"], nargs="+")
    for name in p.parse_args().dataset:
        prepare(name)
