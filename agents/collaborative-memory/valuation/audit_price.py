"""Independent checks for the valuation draft. Synthetic inputs only."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod
from warnings import catch_warnings, filterwarnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog, minimize_scalar
from scipy.special import ndtr


def component_count(subsets, left, right):
    """Merge original items linked by a common part in either partition."""
    components = []
    for index in left + right:
        block = set(subsets[index])
        others = []
        for group in components:
            if group & block:
                block.update(group)
            else:
                others.append(group)
        components = others + [block]
    return len(components)


def check_profiles():
    """Enumerate all samples with multiplicities and integer mass coefficients."""
    k, n = 5, 4
    raw = np.array(list(product((-1, 1), repeat=k)), dtype=np.int64)
    sub = [(i,) for i in range(k)] + list(combinations(range(k), 2))
    features = np.stack([raw[:, s].prod(1) for s in sub], axis=1)
    ix = np.array(list(combinations_with_replacement(range(2**k), n)))
    mult = np.array(
        [factorial(n) // prod(factorial(t) for t in Counter(row).values()) for row in ix]
    )
    den = 2 ** (k * n)
    assert mult.sum() == den
    tables = features[ix].sum(1)
    parity = raw.prod(1)[ix]
    total = parity.sum(1)

    # weights[j] holds the coefficient of theta**j for each multiset, scaled by den.
    weights = np.zeros((n + 1, len(ix)), dtype=np.int64)
    weights[0] = mult
    for r in parity.T:
        weights[1:] += weights[:-1] * r
    cells, group = np.unique(tables, axis=0, return_inverse=True)
    low = np.full(len(cells), n)
    high = -low
    np.minimum.at(low, group, total)
    np.maximum.at(high, group, total)
    ambiguous = low != high
    print(
        "samples, multisets, tables, ambiguous sums",
        den, len(ix), len(cells), ambiguous.sum(),
    )
    print("probability of ambiguity at theta=0", mult[ambiguous[group]].sum() / den)

    parts = [
        p
        for p in combinations(range(len(sub)), 3)
        if sorted(i for col in p for i in sub[col]) == list(range(k))
    ]
    unit = np.eye(n + 1, dtype=np.int64)
    for j in range(1, n + 1):
        poly = np.array(
            [
                sum((-1) ** (j - t) * comb(c, t) * comb(n - c, j - t) for t in range(j + 1))
                for c in range(n + 1)
            ]
        )
        numerator = poly[(tables[:, parts[0]] + n) // 2].prod(1)
        assert np.array_equal(weights @ numerator, unit[j] * den * comb(n, j))
        # Exchangeability allows conditioning on the count of positive row parities.
        for u in range(n + 1):
            mask = total == 2 * u - n
            assert mult[mask] @ numerator[mask] == mult[mask].sum() * poly[u]
        if j == 1:
            tie = total == 0
            optimistic = weights @ (np.sign(total) * numerator)
            signed = weights @ (np.sign(total) * numerator - n * tie)
            sign_coeff = weights @ np.sign(total)
            assert sign_coeff[-1] == 0
            target = n * np.r_[0, sign_coeff[:-1]]
            assert np.array_equal(signed, target)
            assert np.array_equal(signed, weights @ (abs(total) - n * tie))
            print("v_n, uncorrected", signed / (2 * n * den), optimistic / (2 * n * den))

    # Products of column sums are n times each partition's order-one statistic.
    products = np.stack([tables[:, p].prod(1) for p in parts], axis=1)
    cross = np.stack([products.T @ (w[:, None] * products) for w in weights])
    for i, j in product(range(len(parts)), repeat=2):
        ell = component_count(sub, parts[i], parts[j])
        expected = unit[0] * n**ell + unit[2] * n * (n - 1) * 2 ** (ell - 1)
        assert np.array_equal(cross[:, i, j], den * expected)
    print("partition pairs", len(parts) ** 2)

    # Scaled Hermite polynomials n^(3/2) H1 and 2 n^3 H2.
    assert np.array_equal(weights @ products.sum(1), den * n * len(parts) * unit[1])
    terms = Counter(tuple(sorted(p + q)) for p, q in product(parts, repeat=2))
    h2 = np.zeros(len(ix), dtype=np.int64)
    i2_times_four = 0
    for power, count in terms.items():
        degree = Counter(power)
        i2_times_four += count**2 * prod(factorial(v) for v in degree.values())
        h2 += count * prod(
            tables[:, i] if r == 1 else tables[:, i] ** 2 - n for i, r in degree.items()
        )
    coefficients = weights @ h2
    assert coefficients[2] * 2 == den * n * (n - 1) * i2_times_four
    assert np.all(coefficients[[1, 3, 4]] == 0)
    print(
        "I1, I2, E H2 coefficients",
        len(parts), i2_times_four / 4, coefficients / (2 * n**3 * den),
    )


def check_pricing(sigma):
    """Normalize the second moment by a^2, value by a and noise by a^2."""

    def objective(d):
        w = 1 / 16 + d / 2 if d <= 1 / 8 else np.sqrt(2 * d) / 4
        return -w * ndtr(-d / sigma)

    opt = minimize_scalar(objective, method="bounded", bounds=(0, 0.5))
    formula = -min(opt.fun, objective(0), objective(0.5))
    # Find a hard pair on the grid without using the formula for the modulus.
    t = np.linspace(0, 1, 241)
    gap = (np.sqrt(t[:, None]) - t[None, :]) / 4
    pair = gap * ndtr(-abs(t[:, None] - t[None, :]) / (2 * sigma))
    i, h = np.unravel_index(np.argmax(pair), pair.shape)
    price = (np.sqrt(t[i]) + t[h]) / 4
    edges = np.unique(
        np.r_[-np.inf, np.linspace(-4 * sigma, 1 + 4 * sigma, 241), (t[i] + t[h]) / 2, np.inf]
    )
    prob = np.diff(ndtr((edges[None, :] - t[:, None]) / sigma), axis=1)
    buy = np.maximum(price - t / 2, 0)
    skip = np.maximum(np.sqrt(t) / 2 - price, 0)
    matrix = np.vstack([prob * buy[:, None], -prob * skip[:, None]])
    # Each bin has its own purchase probability. The last variable is worst regret.
    with catch_warnings():
        # SciPy forwards this HiGHS setting directly to the solver.
        filterwarnings("ignore", "Unrecognized options detected.*threads.*", OptimizeWarning)
        fit = linprog(
            np.r_[np.zeros(prob.shape[1]), 1],
            np.c_[matrix, -np.ones(len(matrix))],
            np.r_[0 * buy, -skip],
            bounds=(0, 1),
            method="highs",
            options={"threads": 1},
        )
    assert fit.success and pair.max() - 2e-7 <= fit.fun
    assert abs(fit.fun - formula) < 1e-5
    print("noise, grid pair, grid LP, formula", sigma, pair.max(), fit.fun, formula)


def rank_mod(matrix, prime):
    rank = 0
    for col in range(matrix.shape[1]):
        nz = np.flatnonzero(matrix[rank:, col])
        if not nz.size:
            continue
        i = rank + nz[0]
        matrix[[rank, i]] = matrix[[i, rank]]
        inverse = pow(int(matrix[rank, col]), -1, prime)
        matrix[rank, col:] = (matrix[rank, col:] * inverse) % prime
        below = matrix[rank + 1 :, col:]
        below[:] = (below - below[:, :1] * matrix[rank, col:]) % prime
        rank += 1
    return rank


def check_snapshots():
    """Test integer Jacobians with positive integer arguments by reduction modulo 1009."""
    k, prime = 5, 1009
    rng = np.random.default_rng(20261219)
    for p in range(1, 10):
        d, contexts = p + k, 2**p
        x = np.array(list(product((0, 1), repeat=d)), dtype=np.int64)
        features = np.column_stack(
            [np.ones(len(x), dtype=np.int64), x]
            + [x[:, i] * x[:, j] for i, j in combinations(range(d), 2)]
        )
        columns = features.shape[1]
        count = (contexts + columns - 1) // columns
        blocks = []
        for _ in range(count):
            # Include the scale column. Ignore the common known probability denominator.
            weights = (2 * x[:, p:] - 1).prod(1)
            for column, z in zip(features.T, rng.integers(1, prime, size=columns)):
                weights = (weights * (1 + column * (z - 1))) % prime
            jac = (features * weights[:, None]).reshape(contexts, 2**k, columns).sum(1)
            blocks.append(jac % prime)
        rank = rank_mod(np.hstack(blocks), prime)
        print("p, parameters per table, table count, rank", p, columns, count, rank)
        assert rank == contexts


if __name__ == "__main__":
    check_profiles()
    for noise in (0.06, 0.10, 0.25, 0.50, 1.5, 5.0):
        check_pricing(noise)
    check_snapshots()
