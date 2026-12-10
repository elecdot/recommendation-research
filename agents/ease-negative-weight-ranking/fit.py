"""Fit exact ridge EASE, using the smaller of the item and user Gram matrices."""

import argparse
from pathlib import Path

import numpy as np
from data import ART
from scipy import sparse
from scipy.linalg.lapack import dpotrf, dpotri


def temporary(path):
    return path.with_suffix(".partial.npy")


def gram(folder, tag, x, dual):
    path = folder / f"gram-{tag}.npy"
    if not path.exists():
        design = x.T.tocsr() if dual else x
        product = (design.T @ design).tocsc()
        disk = np.lib.format.open_memmap(
            temporary(path), mode="w+", dtype=np.float32, shape=product.shape, fortran_order=True
        )
        product.toarray(out=disk)
        disk.flush()
        del disk
        temporary(path).replace(path)
    return np.load(path, mmap_mode="r")


def inverse(gram_matrix, ridge):
    result = np.array(gram_matrix, dtype=np.float64, order="F", copy=True)
    np.fill_diagonal(result, result.diagonal() + ridge)
    factor, info = dpotrf(result, lower=1, clean=0, overwrite_a=1)
    if info:
        raise ValueError(f"Cholesky factorization failed, LAPACK info={info}")
    result, info = dpotri(factor, lower=1, overwrite_c=1)
    if info:
        raise ValueError(f"Cholesky inverse failed, LAPACK info={info}")
    for j in range(len(result)):
        result[j, j + 1 :] = result[j + 1 :, j]
    return result


def target_blocks(x, inv, dual, size=192):
    """Yield target-by-history rows; the denominator belongs to the target."""
    n = x.shape[1]
    if dual:
        xt = x.T.tocsr().astype(np.float64)
    for start in range(0, n, size):
        stop = min(start + size, n)
        local, target = np.arange(stop - start), np.arange(start, stop)
        if dual:
            # Woodbury gives P=(I-X'QX)/ridge; the ridge scale cancels in B.
            intermediate = xt[start:stop] @ inv.T
            block = (xt @ np.ascontiguousarray(intermediate.T)).T
            denominator = 1 - block[local, target]
            block /= denominator[:, None]
        else:
            block = -inv[:, start:stop].T / inv.diagonal()[start:stop, None]
        block[local, target] = 0
        yield start, np.ascontiguousarray(block, dtype=np.float32)


def weights_path(folder, tag, ridge):
    return folder / f"weights-{tag}-{ridge:g}.npy"


def fit(folder: Path, tag, ridge):
    path = weights_path(folder, tag, ridge)
    if path.exists():
        return path
    x = sparse.load_npz(folder / f"fit-{tag}.npz").tocsr()
    # A fit-cold item has an all-zero row and column in B. Reinsert those
    # tied candidates in the scorer; the prune fraction uses the full catalog.
    x = x[:, x.getnnz(axis=0) > 0].tocsr()
    dual = x.shape[0] < x.shape[1]
    base = gram(folder, tag, x, dual)
    print(f"{folder.name} {tag} ridge={ridge:g} inverse dimension={len(base)}", flush=True)
    precision = inverse(base, ridge)
    del base
    count = x.shape[1]
    disk = np.lib.format.open_memmap(temporary(path), mode="w+", dtype=np.float32, shape=(count, count))
    for start, block in target_blocks(x, precision, dual):
        disk[start : start + len(block)] = block
    disk.flush()
    del disk
    temporary(path).replace(path)
    print(f"saved {path.name}", flush=True)
    return path


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("fit", choices=["full", "cap8", "matched"])
    p.add_argument("ridge", type=float, nargs="+")
    a = p.parse_args()
    for ridge in a.ridge:
        fit(ART / a.dataset, a.fit, ridge)
