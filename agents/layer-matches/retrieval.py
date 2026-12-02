"""Build a label-independent cloud shortlist shared by every device scoring rule."""

import argparse

import numpy as np
from scipy import sparse
from sklearn.utils.extmath import randomized_svd

from data import ART, CORPORA, normalized, role_users


CAP = {"cal": 512, "select": 1024, "test": np.iinfo(np.int32).max}
INVENTORY = 1024


def top_ids(scores, k):
    """Descending score, ascending item ID, including ties at the partition boundary."""
    first = np.argpartition(-scores, k - 1, axis=1)[:, :k]
    result = np.empty_like(first, dtype=np.int32)
    for n, (row, ids) in enumerate(zip(scores, first)):
        cutoff = row[ids].min()
        above = ids[row[ids] > cutoff]
        tied = np.flatnonzero(row == cutoff)[:k - len(above)]
        ids = np.concatenate((above, tied))
        result[n] = ids[np.lexsort((ids, -row[ids]))]
    return result


def prepare(name, parts):
    folder = ART / name
    fit, val = [sparse.load_npz(folder / f"{x}.npz") for x in ("fit", "val")]
    factors = folder / "cloud.npz"
    if not factors.exists():
        u, s, v = randomized_svd(normalized(fit), n_components=48, n_iter=4, random_state=1903)
        np.savez(factors, user=u * s, item=v.T)
    with np.load(factors) as saved:
        u, i = saved["user"], saved["item"]
    for part in parts:
        labels = sparse.load_npz(folder / "test.npz") if part == "test" else val
        ids = role_users(name, part, labels, CAP[part])
        seen = fit + val if part == "test" else fit
        rank = []
        for start in range(0, len(ids), 96):
            batch = ids[start:start + 96]
            scores = u[batch] @ i.T
            r, c = seen[batch].nonzero()
            scores[r, c] = -np.inf
            rank.append(top_ids(scores, INVENTORY))
        np.savez(folder / f"candidates-{part}.npz", users=ids, rank=np.vstack(rank))
        print(name, part, len(ids), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="+", choices=CORPORA)
    parser.add_argument("--parts", nargs="+", choices=CAP.keys(), default=["cal", "select"])
    args = parser.parse_args()
    for dataset in args.datasets:
        prepare(dataset, args.parts)
