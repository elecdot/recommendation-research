"""Decompose a fitted scorer into positive evidence, negative mass and references."""

import ctypes
import subprocess
from contextlib import contextmanager
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from data import ART, HERE
from fit import weights_path
from scipy import sparse


def cutoff(weights, catalog):
    # kth magnitude over the entire catalog, including implicit zeros for cold items.
    keep = catalog * catalog - int(np.ceil(0.99 * (catalog * catalog - 1)))
    if keep >= weights.size:
        return 0.0
    rng = np.random.default_rng(4751)
    sample = abs(weights.flat[rng.integers(weights.size, size=500000)])
    limit = np.quantile(sample, max(0, 1 - 1.6 * keep / weights.size))
    if limit <= 0:
        limit = np.nextafter(np.float32(0), np.float32(1))
    retained = []
    for start in range(0, len(weights), 192):
        block = abs(weights[start : start + 192])
        retained.append(block[block >= limit])
    large = np.concatenate(retained)
    if len(large) < keep:
        if limit == np.nextafter(np.float32(0), np.float32(1)):
            return 0.0
        raise RuntimeError("Pruning sample failed to bracket the exact quantile")
    large.partition(len(large) - keep)
    return float(large[-keep])


def membership(groups, mass):
    return sparse.csr_matrix(
        (mass, (groups, np.arange(len(groups)))), shape=(int(groups.max()) + 1, len(groups))
    )


@dataclass
class Fold:
    h: sparse.csr_matrix
    y: sparse.csr_matrix
    dislikes: sparse.csr_matrix
    known_dislikes: sparse.csr_matrix
    sample: np.ndarray

    def labels(self, start, end):
        labels = (self.y[start:end] - self.dislikes[start:end]).toarray().astype(np.int8)
        for mask in (self.h[start:end], self.known_dislikes[start:end]):
            observed = mask.nonzero()
            assert np.all(labels[observed] == 0)
            labels[observed] = -2
        return labels


def load_fold(folder, name, sample_size=0):
    h, y = [sparse.load_npz(folder / f"{name}-{kind}.npz").tocsr() for kind in ("history", "target")]
    extra = []
    for kind in ("dislike", "known-dislike"):
        path = folder / f"{name}-{kind}.npz"
        extra.append(sparse.load_npz(path).tocsr() if path.exists() else sparse.csr_matrix(h.shape))
    sample = np.arange(h.shape[0])
    if sample_size and sample_size < len(sample):
        sample = np.sort(np.random.default_rng(78291).choice(sample, sample_size, replace=False))
    assert np.all(np.diff(y.indptr)[sample] > 0)
    return Fold(*(a[sample] for a in (h, y, *extra)), sample)


@dataclass
class Components:
    positive: np.ndarray
    magnitude: np.ndarray
    support: np.ndarray | None
    counts: np.ndarray
    means: np.ndarray
    degree_means: np.ndarray
    cutoff: float
    direct: np.ndarray | None = None
    direct_means: np.ndarray | None = None


@contextmanager
def components(
    folder, fit, ridge, density, fold, need_support=False, need_direct=False, weight_file=None
):
    train = sparse.load_npz(folder / f"fit-{fit}.npz").tocsr()
    freq = train.getnnz(axis=0)
    warm = np.flatnonzero(freq)
    n = train.shape[1]
    h = fold.h[:, warm].tocsr()
    weight = np.load(weight_file or weights_path(folder, fit, ridge), mmap_mode="r")
    assert weight.shape == (len(warm), len(warm))
    threshold = cutoff(weight, n) if density == "p01" and weight_file is None else 0.0
    pop = freq[warm]
    groups = np.floor(np.log2(pop)).astype(int)
    pool = membership(groups, pop.astype(np.float64))
    totals = np.asarray(pool.sum(axis=1))
    counts = (h @ membership(groups, np.ones(len(warm), np.float32)).T).toarray()
    means = np.zeros((len(totals), n), np.float32)
    if need_direct:
        source_users = train[:, warm].T.tocsr()
        direct_means = np.zeros_like(means)
    else:
        direct_means = None
    with TemporaryDirectory(prefix="score-", dir=ART) as tmp:

        def array(label):
            return np.memmap(Path(tmp) / label, dtype=np.float32, mode="w+", shape=fold.h.shape)

        pos, mag = array("positive"), array("magnitude")
        support = array("support") if need_support else None
        direct = array("direct") if need_direct else None
        for start in range(0, len(warm), 256):
            stop = min(start + 256, len(warm))
            cols = warm[start:stop]
            block = np.array(weight[start:stop].T, dtype=np.float32, order="C")
            if threshold > 0:
                block[abs(block) < threshold] = 0
            p = np.maximum(block, 0)
            m = np.maximum(-block, 0)
            # Pruning often leaves very few entries. Use sparse products for that case.
            if density == "p01":
                pos[:, cols] = (h @ sparse.csr_matrix(p)).toarray()
                mag[:, cols] = (h @ sparse.csr_matrix(m)).toarray()
            else:
                pos[:, cols] = h @ p
                mag[:, cols] = h @ m
            numer = pool @ m
            denom = np.broadcast_to(totals, numer.shape).copy()
            denom[groups[start:stop], np.arange(stop - start)] -= pop[start:stop]
            means[:, cols] = np.divide(numer, denom, out=np.zeros_like(numer), where=denom > 0)
            if need_direct:
                links = (source_users[start:stop] @ source_users.T).T.tocsr()
                links.data.fill(1)
                direct_m = links.multiply(m).tocsr()
                direct[:, cols] = (h @ direct_m).toarray()
                direct_num = (pool @ direct_m).toarray()
                direct_means[:, cols] = np.divide(
                    direct_num, denom, out=np.zeros_like(direct_num), where=denom > 0
                )
            if need_support:
                signed_location = m > 0
                mass = pool @ signed_location
                conditional = np.divide(numer, mass, out=np.zeros_like(numer), where=mass > 0)
                replacement = np.asarray(signed_location * conditional[groups], dtype=np.float32)
                if density == "p01":
                    support[:, cols] = (h @ sparse.csr_matrix(replacement)).toarray()
                else:
                    support[:, cols] = h @ replacement
        # A competing background has access only to the target's popularity.
        # Quarter octaves preserve much of the skew without using target identity.
        degree_means = np.zeros_like(means)
        target_groups = np.floor(4 * np.log2(pop)).astype(int)
        for group in np.unique(target_groups):
            same = warm[target_groups == group]
            degree_means[:, same] = means[:, same].mean(axis=1, keepdims=True)
        yield Components(
            pos, mag, support, counts, means, degree_means, threshold, direct, direct_means
        )


def library():
    source = HERE / "metrics.cpp"
    path = ART / f"metrics-{sha256(source.read_bytes()).hexdigest()[:12]}.so"
    if not path.exists():
        temp = path.with_suffix(".partial.so")
        subprocess.run(
            ["c++", "-O3", "-std=c++17", "-fopenmp", "-shared", "-fPIC", str(source), "-o", str(temp)],
            check=True,
        )
        temp.replace(path)
    function = ctypes.CDLL(str(path)).evaluate_rules
    function.argtypes = [ctypes.c_int] * 4 + [ctypes.c_void_p] * 7
    function.restype = None
    return function


def rank_block(kernel, positive, mass, background, labels, coefficients, ks):
    """Evaluate positive + c0*mass + c1*background for this batch."""
    users, items = positive.shape
    out = np.empty((users, len(coefficients), len(ks), 4), dtype=np.float64)
    args = [ks, positive, mass, background, labels, coefficients, out]
    kernel(users, items, len(coefficients), len(ks), *(a.ctypes.data for a in args))
    return out


def measure(comp, fold, pairs, ks, reference="item", signal="actual"):
    """Return user x rule x cutoff x (NDCG, recall, capped recall, dislike recall)."""
    kernel = library()
    ks = np.asarray(ks, dtype=np.int32)
    assert np.all(np.diff(ks) > 0) and ks[0] > 0 and ks[-1] < fold.h.shape[1]
    coefficients = np.asarray([[b, a - b] for a, b in pairs], dtype=np.float32)
    out = np.empty((fold.h.shape[0], len(pairs), len(ks), 4), dtype=np.float64)
    means = comp.means if reference == "item" else comp.degree_means
    magnitude = comp.magnitude if signal == "actual" else comp.support
    for start in range(0, len(out), 64):
        end = min(start + 64, len(out))
        positive = np.asarray(comp.positive[start:end], order="C")
        mass = np.asarray(magnitude[start:end], order="C")
        background = np.ascontiguousarray(comp.counts[start:end] @ means)
        labels = fold.labels(start, end)
        out[start:end] = rank_block(kernel, positive, mass, background, labels, coefficients, ks)
    return out
