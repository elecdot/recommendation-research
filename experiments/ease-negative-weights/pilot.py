"""Compare two uses of EASE's negative weights on MovieLens-1M development users."""

import csv
from hashlib import file_digest
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy import linalg, sparse


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "artifacts/ease-negative-weights/ml-1m.zip"


def data():
    with ARCHIVE.open("rb") as source:
        assert file_digest(source, "sha256").hexdigest() == (
            "a6898adb50b9ca05aa231689da44c217cb524e7ebd39d264c56e2832f2c54e20"
        )
    users, items = [], []
    with ZipFile(ARCHIVE) as archive, archive.open("ml-1m/ratings.dat") as source:
        for line in source:
            user, item, rating, _ = line.split(b"::")
            if int(rating) >= 4:
                users.append(int(user))
                items.append(int(item))
    rows = sparse.csr_matrix((np.ones(len(users)), (users, items)))
    eligible = np.flatnonzero(np.diff(rows.indptr) >= 5)
    perm = np.random.RandomState(98765).permutation(eligible)
    train = rows[perm[:-1600]].tocsr()
    warm = train.getnnz(axis=0) > 0
    train = train[:, warm].tocsr()
    dev = rows[np.sort(perm[-1600:-800])][:, warm].tocsr()
    dev = dev[np.diff(dev.indptr) >= 5]
    rng = np.random.RandomState(98765)
    target = dev.copy()
    target.data.fill(0)
    for start, end in zip(dev.indptr[:-1], dev.indptr[1:]):
        picked = rng.choice(end - start, size=(end - start) // 5, replace=False)
        target.data[start + picked] = 1
    target.eliminate_zeros()
    return train, (dev - target).tocsr(), target


def ndcg(scores, history, target, k=100):
    scores[history.nonzero()] = -np.inf
    # Stable full sort defines all score ties by smaller catalog index.
    order = np.argsort(-scores, axis=1, kind="stable")[:, :k]
    rows = np.arange(history.shape[0])[:, None]
    hits = target.toarray()[rows, order]
    weight = 1 / np.log2(np.arange(k) + 2)
    ideal = np.cumsum(weight)[np.minimum(np.diff(target.indptr), k) - 1]
    return np.mean((hits @ weight) / ideal)


def thin_rows(matrix, limit):
    rng = np.random.default_rng(24137)
    limited = matrix.copy()
    for start, end in zip(limited.indptr[:-1], limited.indptr[1:]):
        if end - start > limit:
            keep = rng.choice(end - start, limit, replace=False)
            limited.data[start:end] = 0
            limited.data[start + keep] = 1
    limited.eliminate_zeros()
    return limited


def evaluate(train, history, target, ridge, setting):
    gram = (train.T @ train).toarray()
    frequency = np.diag(gram).copy()
    np.fill_diagonal(gram, frequency + ridge)
    precision = linalg.solve(gram, np.eye(len(gram)), assume_a="pos")
    weights = -precision / precision.diagonal()
    np.fill_diagonal(weights, 0)
    pos = history @ np.maximum(weights, 0)
    magnitude = np.maximum(-weights, 0)
    total = history @ magnitude

    # Expected inhibition if source identities are redrawn from train exposure,
    # conditioning on the source's popularity octave and the target being unseen.
    degree = np.floor(np.log2(np.maximum(frequency, 1))).astype(int)
    expected = np.zeros_like(total)
    for group in np.unique(degree):
        member = degree == group
        mass = frequency[member]
        denominator = mass.sum() - member * frequency
        mean = np.divide(mass @ magnitude[member], denominator,
                         out=np.zeros_like(frequency), where=denominator > 0)
        expected += np.asarray(history[:, member].sum(axis=1)) * mean

    for label, a, b in [
        ("signed", -1, -1), ("clip", 0, 0), ("absolute", 1, 1),
        ("subtract_target_background", -1, 0), ("add_target_background", 1, 0),
        ("subtract_residual", 0, -1), ("add_residual", 0, 1),
        ("subtract_background_add_residual", -1, 1),
        ("add_background_subtract_residual", 1, -1),
    ]:
        value = ndcg(pos + a * expected + b * (total - expected), history, target)
        yield setting, ridge, history.shape[0], label, a, b, f"{value:.7f}"


if __name__ == "__main__":
    train, h, y = data()
    with (HERE / "pilot.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["fit_history", "ridge", "validation_users", "rule",
                         "background_multiplier", "residual_multiplier", "ndcg100"])
        for setting, x in [("complete", train), ("cap8", thin_rows(train, 8))]:
            for ridge in ([50, 200, 500] if setting == "complete" else [5, 20, 80]):
                writer.writerows(evaluate(x, h, y, ridge, setting))
