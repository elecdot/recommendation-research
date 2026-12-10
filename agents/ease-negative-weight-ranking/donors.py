"""Swap a user's negative residual with real validation histories of similar composition."""

import numpy as np
from data import ART
from scipy import sparse
from scipy.spatial import cKDTree
from scoring import Fold, components, library, load_fold, rank_block
from study import RESULTS, SETTINGS, read_rows, write_rows


def descriptors(counts):
    length = counts.sum(axis=1)
    proportions = counts / np.maximum(1, length[:, None])
    # One octave of length difference has distance one. Root frequencies give
    # Hellinger geometry to the popularity histogram.
    return length, np.column_stack([np.log2(1 + length), np.sqrt(proportions)])


def run(name, tag, density):
    folder = ART / name
    choice = next(
        r
        for r in read_rows(RESULTS / "choices.csv")
        if (r["dataset"], r["fit"], r["density"], r["family"]) == (name, tag, density, "split")
    )
    ridge, a, b = [float(choice[k]) for k in ("ridge", "a", "b")]
    donor, test = load_fold(folder, "val", 2048), load_fold(folder, "test")
    h = sparse.vstack([donor.h, test.h], format="csr")
    empty = sparse.csr_matrix(h.shape)
    combined = Fold(h, empty, empty, empty, np.arange(h.shape[0]))
    n = donor.h.shape[0]
    ks = np.asarray([20, 100, 500], np.int32)
    zero = np.zeros((1, 2), np.float32)
    kernel = library()

    def evaluate(score, labels):
        p = np.ascontiguousarray(score, dtype=np.float32)
        return rank_block(kernel, p, p, p, labels, zero, ks)[:, 0]

    with components(folder, tag, ridge, density, combined) as comp:
        length, traits = descriptors(comp.counts)
        distance, ids = cKDTree(traits[:n]).query(traits[n:], k=32)
        unit = np.empty((n, h.shape[1]), np.float32)
        for start in range(0, n, 64):
            sl = slice(start, min(start + 64, n))
            unit[sl] = (comp.magnitude[sl] - comp.counts[sl] @ comp.means) / np.maximum(
                1, length[sl, None]
            )
        output = {key: [] for key in ("own", "mean", "donor", "pooled32")}
        for start in range(0, len(test.sample), 32):
            end = min(start + 32, len(test.sample))
            here = slice(n + start, n + end)
            e = comp.counts[here] @ comp.means
            base = comp.positive[here] + np.float32(a) * e
            own = base + np.float32(b) * (comp.magnitude[here] - e)
            labels = test.labels(start, end)
            output["own"].append(evaluate(own, labels))
            output["mean"].append(evaluate(base, labels))
            borrowed = []
            multiplier = np.float32(b) * length[here, None]
            for other in ids[start:end, :8].T:
                borrowed.append(evaluate(base + multiplier * unit[other], labels))
            output["donor"].append(np.mean(borrowed, axis=0))
            neighbors = sparse.csr_matrix(
                (
                    np.full((end - start) * 32, 1 / 32, np.float32),
                    ids[start:end].ravel(),
                    np.arange(end - start + 1) * 32,
                ),
                shape=(end - start, n),
            )
            output["pooled32"].append(evaluate(base + multiplier * (neighbors @ unit), labels))
    output = {key: np.concatenate(v) for key, v in output.items()}
    np.savez_compressed(folder / f"events-donor-{density}.npz", **output)
    rows = []
    for label, event in output.items():
        for j, k in enumerate(ks):
            v = event[:, j, 0]
            paired = output["own"][:, j, 0] - v
            rows.append(
                {
                    "model": label,
                    "k": k,
                    "n": len(v),
                    "ndcg": f"{v.mean():.9f}",
                    "own_minus": f"{paired.mean():.9f}",
                    "paired_se": f"{paired.std(ddof=1) / np.sqrt(len(v)):.9f}",
                    "median_match_distance": f"{np.median(distance[:, :8]):.6f}",
                }
            )
    write_rows(RESULTS / "donors" / f"{name}-{density}.csv", rows)
    print("donors", name, density, flush=True)


if __name__ == "__main__":
    for setting in SETTINGS[:3]:
        run(*setting)
