"""Finite checks for feedback.tex. No data files or fitted parameters."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, perm

import numpy as np


def signs(length):
    return np.array(list(product((-1, 1), repeat=length)), dtype=np.int64)


def reduced_bytes(numerators, denominators):
    divisor = np.gcd(numerators, denominators)
    return np.stack((numerators // divisor, denominators // divisor)).tobytes()


def check_separation():
    """Enumerate full laws, including the spike and all possible targets."""
    t = 8
    m = t + 1
    z = signs(t)
    parity = z.prod(axis=1)
    even = np.column_stack((z, parity))
    odd = np.column_stack((z, -parity))
    profiles = np.vstack((even, odd))
    positions = {tuple(row): i for i, row in enumerate(even)}
    # An odd vertex identifies its feedback cell at each hidden coordinate.
    other = np.zeros((len(z), m), dtype=np.int64)
    for i, row in enumerate(odd):
        for j in range(m):
            neighbor = row.copy()
            neighbor[j] *= -1
            other[i, j] = positions[tuple(neighbor)]
    addresses = [tuple(row[3 : t - 2]) for row in z]
    free = sorted({key for key in addresses if key.count(-1) >= 2})
    for name, amplitude, expected in [
        ("A", 1, (1, 16, 16)),
        ("B", 6, (16, 1, 16)),
    ]:
        policies, coin_reports, initial_reports = set(), set(), set()
        for bits in signs(len(free)):
            table = dict(zip(free, bits, strict=True))
            theta = np.array([table.get(key, 1) for key in addresses])
            weight = 10 + amplitude * z[:, :3].prod(axis=1) * theta
            mass = np.concatenate((np.full(len(z), 8), weight))
            mass[positions[tuple([1] * m)]] += 3 * mass.sum()
            total = mass.sum()
            assert total == 18432
            assert np.all(mass @ profiles == total * 3 // 4)
            gram = profiles.T @ (mass[:, None] * profiles)
            target = 3 * np.ones((m, m), dtype=np.int64) + np.eye(m, dtype=np.int64)
            assert np.array_equal(gram, target * (total // 4))
            numerator = odd * (weight[:, None] - mass[other])
            assert np.all(numerator != 0)
            denominator = weight[:, None] + mass[other]
            policies.add(np.sign(numerator).tobytes())
            coin_reports.add(reduced_bytes(abs(numerator), 2 * denominator))
            initial_reports.add(reduced_bytes(np.maximum(-numerator, 0), denominator))
        result = tuple(map(len, (policies, coin_reports, initial_reports)))
        assert result == expected
        print(
            f"family {name} | laws {2 ** len(free)} | cells per law {m * len(z)}"
            f" | distinct (action, coin loss, initial loss) {result}"
        )


def signed_cells(rows, history, target, feedback):
    """Compute n times the signed numerator directly from matching rows."""
    t = len(history)
    ids = (rows[:, history] > 0) @ (1 << np.arange(t - 1, -1, -1))
    values = np.zeros(2**t, dtype=np.int64)
    np.add.at(values, ids, rows[:, target])
    np.add.at(values, (2**t - 1) - ids, -rows[:, target])
    # For t=9 only the linear Walsh terms need to be removed.
    assert t == 9
    return values * 2 ** (t - 1) - feedback @ (rows[:, history].T @ rows[:, target])


def check_kernel(rng):
    """Compare exact cell sums with the normalized Krawtchouk recurrence."""
    d, t, n = 12, 9, 7
    feedback = signs(t)
    first = rng.choice([-1, 1], size=(n, d))
    second = rng.choice([-1, 1], size=(n, d))
    second[0] = -first[1]
    second[1] = first[3]
    second[1, 2] *= -1
    direct = 0
    count = 0
    for history in combinations(range(d), t):
        for target in range(d):
            if target in history:
                continue
            lhs = signed_cells(first, history, target, feedback)
            rhs = signed_cells(second, history, target, feedback)
            direct += int(lhs @ rhs)
            count += len(feedback)
    spectrum = Fraction()
    for dot in (first @ second.T).flat:
        previous, current = Fraction(1), Fraction(int(dot), d)
        for k in range(1, t + 1):
            previous, current = current, (int(dot) * current - k * previous) / (d - k)
            if (k + 1) % 2 == 0 and 4 * (k + 1) >= t:
                spectrum += comb(t, k) * current
    assert Fraction(direct, count) == spectrum
    print(f"kernel | cells {count} | direct and spectral sums agree at {spectrum}")


def tensor_power_sum(vectors, order):
    """The sum over distinct ordered indices, with no symmetry shortcuts."""
    idx = np.array(list(permutations(range(len(vectors)), order)))
    result = vectors[idx[:, 0]]
    for col in range(1, order):
        result = (result[:, :, None] * vectors[idx[:, col], None, :]).reshape(len(idx), -1)
    return result.sum(axis=0)


def check_unbiased():
    support = np.array([[1, 1, 0], [0, -2, 1], [2, 0, -1]], dtype=np.int64)
    center = support.mean(axis=0)
    covariance = np.cov(support.T, bias=True)
    norm = np.linalg.eigvalsh(covariance)[-1]
    K = 5
    trials = np.array(list(product(range(len(support)), repeat=K)))
    expected = np.array([1], dtype=np.int64)
    for k in range(1, K):
        expected = np.kron(expected, support.sum(axis=0))
        numerators = np.stack([tensor_power_sum(support[idx], k) for idx in trials])
        assert np.array_equal(
            numerators.sum(axis=0) * len(support) ** k,
            len(trials) * perm(K, k) * expected,
        )
        second = (numerators**2).sum() / (len(trials) * perm(K, k) ** 2)
        bound = (center @ center + (covariance.trace() + k * norm) / (K - k)) ** k
        assert 0 < second <= bound
    print(f"U statistics | {len(trials)} outcomes, orders 1..{K-1} | exact means, bounds OK")


def check_correction(rng):
    """Verify the covariance map independently of the asymptotic estimates."""
    n = 64
    alpha = 1 / 128
    for d in (32, 128, 256):
        p = min(0.5, n / d)
        a = 1 - 2 * p
        base = rng.choice([-1, 1], size=(n, d))
        target = np.eye(d) + 2 * alpha * a**2 * (base.T @ base / n - np.eye(d))
        worst, minimum = 0.0, 1.0
        for _ in range(4):
            rows = base * np.where(rng.random((n, d)) < p, -1, 1)
            empirical = rows.T @ rows / n
            residual = (target - alpha * empirical) / (1 - alpha)
            covariance = np.sin(np.pi / 2 * residual)
            np.fill_diagonal(covariance, 1)
            minimum = min(minimum, np.linalg.eigvalsh(covariance)[0])
            reconstructed = alpha * empirical + (1 - alpha) * 2 / np.pi * np.arcsin(covariance)
            worst = max(worst, np.max(np.abs(reconstructed - target)))
        assert minimum > 0.5 and worst < 1e-12
        print(
            f"correction | n={n}, d={d} | smallest eigenvalue {minimum:.6f}"
            f" | maximum error < 1e-12"
        )


def check_decoder(rng):
    """Compare the subset dynamic program to enumerating every tensor entry."""
    m, K = 5, 6
    costs = np.array([1, 1, 2, 5, 12])
    basis, _ = np.linalg.qr(rng.normal(size=(m, m)))
    vectors = rng.normal(size=(K, m)) @ basis
    width = 2 * m + 1
    dynamic = np.zeros((2**m, width))
    dynamic[0, 0] = 1
    for vector in vectors:
        polynomials = np.zeros((m, width))
        for col, cost in enumerate(costs):
            if cost < width:
                polynomials[:, cost] += basis[:, col] * vector[col]
        previous = dynamic.copy()
        for subset in range(1, 2**m):
            for col in range(m):
                if (1 << col) & subset:
                    dynamic[subset] += np.convolve(
                        previous[subset ^ (1 << col)], polynomials[col]
                    )[:width]
    for k in range(1, m + 1):
        tensor = tensor_power_sum(vectors, k)
        indices = np.array(list(product(range(m), repeat=k)))
        tensor[costs[indices].sum(axis=1) > 2 * k] = 0
        for query in combinations(range(m), k):
            bits = sum(1 << i for i in query)
            from_dp = dynamic[bits, : 2 * k + 1].sum() / perm(K, k)
            exact = tensor @ basis[query, indices].prod(axis=1) / perm(K, k)
            assert abs(exact - from_dp) < 1e-12
    print(f"decoder | {2**m - 1} subsets | dynamic and direct errors < 1e-12")


def check_empirical_side_information(rng):
    """Reconstruct the training signs using binary counts and the selected columns."""
    for n, ntypes, m in ((7, 7, 31), (12, 5, 28), (17, 17, 6)):
        types = rng.choice([-1, 1], size=(ntypes, m))
        rows = types[np.arange(n) % ntypes]
        binary = (rows + 1) // 2
        counts = binary.T @ binary
        singles = np.diag(counts)
        gram = 4 * counts - 2 * singles[:, None] - 2 * singles[None, :] + n
        basis = []
        for col in range(m):
            if np.linalg.matrix_rank(gram[:, basis + [col]]) > len(basis):
                basis.append(col)
        message = rows[:, basis]
        coefficients = np.linalg.solve(gram[np.ix_(basis, basis)], gram[basis, :])
        assert np.max(np.abs(message @ coefficients - rows)) < 1e-12
        assert message.size <= n**2
        print(f"empirical | {n}x{m} signs recovered | {message.size} extra bits")


if __name__ == "__main__":
    generator = np.random.default_rng(20261219)
    check_separation()
    check_kernel(generator)
    check_unbiased()
    check_correction(generator)
    check_decoder(generator)
    check_empirical_side_information(generator)
