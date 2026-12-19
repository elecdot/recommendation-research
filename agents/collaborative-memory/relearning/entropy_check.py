"""Small exhaustive diagnostics for large.tex and the independent-table reduction.

All inputs are synthetic. Integer convolutions and parity sums are exact.
Fourier, entropy and determinant evaluations use double precision.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, exp, pi

import numpy as np


def feature_map(d):
    signs = np.asarray(list(product((-1, 1), repeat=d)))
    pairs = list(combinations(range(d), 2))

    def columns(x):
        return np.column_stack([x] + [x[:, i] * x[:, j] for i, j in pairs])

    signed = columns(signs)
    binary = columns((1 + signs) // 2)
    linear = np.eye(signed.shape[1]) * 0.25
    linear[:d, :d] *= 2
    for k, (i, j) in enumerate(pairs, d):
        linear[k, [i, j]] = 0.25
    offset = np.diag(linear)
    np.testing.assert_array_equal(signed @ linear.T + offset, binary)
    return signed, binary, linear


def whiten(features, mass):
    centered = features - mass @ features
    covariance = (centered.T * mass) @ centered
    values, vectors = np.linalg.eigh(covariance)
    assert min(values) > 0
    root = (vectors * (1 / np.sqrt(values))) @ vectors.T
    return centered @ root, root, covariance


def add_counts(left, right):
    out = Counter()
    for a, wa in left.items():
        for b, wb in right.items():
            out[tuple(i + j for i, j in zip(a, b, strict=True))] += wa * wb
    assert out.total() == left.total() * right.total()
    return out


def repeated(features, weights, n):
    step = Counter(dict(zip(map(tuple, features), weights, strict=True)))
    out = Counter({(0,) * features.shape[1]: 1})
    for _ in range(n):
        out = add_counts(out, step)
    return out


def entropy(counts):
    p = np.array(list(counts.values()), dtype=float) / float(counts.total())
    return -p @ np.log(p)


def check_smoothing():
    """Cut atoms before tilting, then compare Fourier and direct convolution."""
    signed, binary, linear = feature_map(2)
    weights = [1, 2, 3, 10]
    p = np.array(weights) / sum(weights)
    dim = binary.shape[1]
    k = 10
    size = k + 2 * dim
    core = repeated(binary, weights, k)
    extra = repeated(binary, weights, dim)
    # A numerical cutoff chosen to leave positive mass on both parts.
    cutoff = exp(0.03) * dim ** (-dim / 2)
    good = Counter({s: w for s, w in extra.items() if w / extra.total() <= cutoff})
    good_prob = good.total() / extra.total()
    assert 0.5 < good_prob < 1
    total = add_counts(core, add_counts(extra, extra))
    accepted = add_counts(core, add_counts(good, good))
    rejected = total - accepted
    for s, w in total.items():
        assert w == accepted[s] + rejected[s]
    assert accepted.total() / total.total() == good_prob**2
    h, hc, ha, hr = map(entropy, (total, core, accepted, rejected))
    assert min(ha, hr) >= hc
    assert h >= good_prob**2 * ha + (1 - good_prob**2) * hr - 1e-12

    y, root, _ = whiten(signed, p)
    mu = p @ binary
    transform = root @ np.linalg.inv(linear)

    def standardized(s, n):
        return (np.asarray(s) - n * mu) @ transform.T

    np.testing.assert_allclose(y, standardized(binary, 1), atol=1e-14)
    # One deterministic empirical tilt, including the signs of all offsets.
    v = standardized((8, 7, 6), k) / k
    assert (8, 7, 6) in core
    m1, m2 = (p @ np.exp(i * (y @ v)) for i in (1, 2))
    assert 1 < m1 < m2 < 2
    edge = size + 1
    freq = np.array(list(product(range(edge), repeat=dim))) * (2 * pi / edge)
    phase = np.exp(1j * freq @ binary.T)
    # Folding into the fundamental box changes the phase but preserves modulus.
    folded = ((freq + pi) % (2 * pi) - pi) @ linear
    folded[:, :2] = (folded[:, :2] + pi / 2) % pi - pi / 2
    alternative = np.exp(1j * folded @ signed.T)
    tilt_weights = p * np.exp(y @ v)
    core_fourier = phase @ tilt_weights
    np.testing.assert_allclose(abs(core_fourier), abs(alternative @ tilt_weights), atol=2e-14)
    keys = np.array(list(good))
    coeff = np.array(list(good.values())) * np.exp(standardized(keys, dim) @ v) / good.total()
    small_fourier = np.exp(1j * freq @ keys.T) @ coeff
    assert abs(np.mean(abs(small_fourier) ** 2) - coeff @ coeff) < 1e-13
    assert coeff @ coeff <= cutoff * m2**dim / good_prob**2
    assert max(abs(small_fourier)) <= m1**dim / good_prob + 1e-14
    fourier = (core_fourier**k * small_fourier**2).reshape((edge,) * dim)
    # With positive phases above the inverse uses the negative-exponent DFT.
    inverted = np.fft.fftn(fourier) / fourier.size
    direct = np.zeros(inverted.shape)
    for key, w in accepted.items():
        direct[key] = w / accepted.total() * exp(standardized(key, size) @ v)
    error = np.max(abs(direct - inverted))
    assert error < 1e-13
    assert max(direct.flat) <= np.mean(abs(fourier))
    print(f"smoothing: P(good)={good_prob:.8f}, H={h:.8f}, H(main)={hc:.8f}, "
          f"H(rejected)={hr:.8f}, H(accepted)={ha:.8f}, Fourier max error={error:.3g}")


def check_tilts():
    """Verify the Schur complement and log determinant inequality at all tilts."""
    signed, binary, linear = feature_map(3)
    weights = [1, 2, 1, 1, 3, 2, 2, 4]
    p = np.asarray(weights) / sum(weights)
    y, root, _ = whiten(signed, p)
    w = np.column_stack([np.ones(len(p)), y])
    bstar = (p * (w**2).sum(axis=1)) @ y
    dim = signed.shape[1]
    k = 8
    counts = repeated(binary, weights, k)
    keys = np.asarray(list(counts))
    tilt = (keys / k - p @ binary) @ np.linalg.inv(linear).T @ root
    density = np.exp(tilt @ y.T)
    mgf = density @ p
    unnormalized = density * p
    tilted = unnormalized / mgf[:, None]

    def moment(rows, mass):
        return np.einsum("bi,ij,il->bjl", mass, rows, rows)

    my = tilted @ y
    centered = y[None, :, :] - my[:, None, :]
    covariance = np.einsum("bi,bij,bil->bjl", tilted, centered, centered)
    lhs = np.linalg.slogdet(covariance)[1]
    rhs = np.linalg.slogdet(moment(w, unnormalized))[1] - (dim + 1) * np.log(mgf)
    np.testing.assert_allclose(lhs, rhs, rtol=0, atol=1e-8)
    gaps = lhs - (tilt @ bstar - (dim + 1) * np.log(mgf))
    assert min(gaps) > -1e-10
    prob = np.asarray(list(counts.values()), dtype=float) / counts.total()
    norm2 = (tilt**2).sum(axis=1)
    fourth = (p @ (y**2).sum(axis=1) ** 2 + (k - 1) * (dim**2 + 2 * dim)) / k**3
    assert abs(prob @ norm2 - dim / k) < 1e-13
    assert abs(prob @ (norm2**2) - fourth) < 1e-13
    good = (norm2 <= 0.5) & ((density**2 @ p) <= 2)
    assert good.any() and not good.all()
    truncated = prob[good] @ tilt[good]
    assert np.linalg.norm(truncated) <= np.sqrt(prob[~good].sum() / k)
    print(f"tilts: {len(tilt)} sums, det identity error={max(abs(lhs-rhs)):.3g}, "
          f"min Jensen gap={min(gaps):.6g}, E|v|^4={fourth:.8f}")


def check_lists():
    """Enumerate all row multisets and a decoder list with nonaligned samples."""
    signed, _, _ = feature_map(3)
    n = 4
    lists = defaultdict(list)
    histograms = []
    for indices in combinations_with_replacement(range(len(signed)), n):
        key = tuple(signed[list(indices)].sum(axis=0))
        counts = np.bincount(indices, minlength=len(signed))
        lists[key].append(counts)
        histograms.append(counts)
    ambiguous = [values for values in lists.values() if len(values) > 1]
    assert len(ambiguous) == 1 and len(ambiguous[0]) == 2
    candidates = np.asarray(ambiguous[0])
    assert np.abs(candidates[0] - candidates[1]).sum() == 2 * n
    # For t=2 and m=3 only one unordered query set is present.
    target = np.array([1, 2, 1, 1, 3, 2, 2, 4])
    for private in histograms:
        distance = np.abs(candidates - private).sum(axis=1)
        nearest = candidates[np.argmin(distance)]
        lhs = np.abs(4 * nearest - target).sum()
        for source in candidates:
            rhs = 2 * np.abs(4 * private - target).sum() + np.abs(4 * source - target).sum()
            assert lhs <= rhs
        for candidate, h in zip(candidates, distance, strict=True):
            first = private[:, None] > np.arange(n)
            second = candidate[:, None] > np.arange(n)
            assert np.count_nonzero(first ^ second) == h
    for h in range(2 * n + 1):
        # The Bernoulli test here has probability 1/4. Its parity bias is 1/2.
        odd = sum(comb(h, j) * 3 ** (h - j) for j in range(1, h + 1, 2))
        assert Fraction(odd, 4**h) == (1 - Fraction(1, 2) ** h) / 2
    print(f"lists: {len(histograms)} empirical laws, {len(lists)} tables, "
          f"{len(histograms)*len(candidates)} private/table-source cases, {2*n+1} parities")


def check_basis():
    """Verify injectivity of labelled basis restrictions, including rank drops."""
    n, m = 3, 4
    bases = {}
    realizations = defaultdict(set)

    def determinant(a):
        if len(a) == 0:
            return 1
        return sum((-1) ** j * v * determinant(np.delete(a[1:], j, axis=1))
                   for j, v in enumerate(a[0]))

    for bits in product((-1, 1), repeat=n * m):
        x = np.asarray(bits).reshape(n, m)
        gram = x.T @ x
        key = tuple(gram.flat)
        if key not in bases:
            basis = []
            for j in range(m):
                trial = basis + [j]
                if determinant(gram[np.ix_(trial, trial)]):
                    basis = trial
            bases[key] = basis
        basis = bases[key]
        assert 1 <= len(basis) <= n
        restriction = tuple(x[:, basis].flat)
        assert restriction not in realizations[key]
        realizations[key].add(restriction)
    assert set(map(len, bases.values())) == set(range(1, n + 1))
    print(f"basis: {2**(n*m)} labelled matrices, {len(bases)} Grams, "
          f"max labelled list={max(map(len, realizations.values()))}")


if __name__ == "__main__":
    check_smoothing()
    check_tilts()
    check_lists()
    check_basis()
