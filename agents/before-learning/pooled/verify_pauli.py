"""Small deterministic checks for the binary-measurement appendix.

Linear algebra only. The menu, confidence and concentration theorems are
analytic assertions, not conclusions of these finite checks.
"""

from itertools import product

import numpy as np


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-9)


def paulis(n):
    one = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    y = 1j * x @ z
    base = [np.array([[1]])]
    for _ in range(n):
        base = [np.kron(a, b) for a, b in product(base, (one, x, y, z))]
    return np.array(base)


def projection(rng, n):
    p = paulis(n)
    d = 2**n
    m = d * d - 1
    x = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
    x = x + x.T.conj()
    x -= np.trace(x) * np.eye(d) / d
    x /= np.linalg.norm(x)
    v, _ = np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
    a = (v * np.repeat([1, -1], d // 2)) @ v.conj().T
    b = p / np.sqrt(d)
    equal((b @ b).sum(axis=0), d * np.eye(d))
    equal((b @ a @ b).sum(axis=0), np.trace(a) * np.eye(d))

    def commutator(a, b):
        return a @ b - b @ a

    f1 = np.trace(1j * commutator(b, a) @ x, axis1=1, axis2=2)
    f2 = np.trace(-commutator(b, commutator(b, a)) @ x, axis1=1, axis2=2)
    equal(f2.sum(), -2 * d * np.trace(a @ x))
    equal(f1 @ f1, np.linalg.norm(commutator(a, x)) ** 2)

    p = p[1:]
    rows, _ = np.linalg.qr(rng.standard_normal((m, max(1, m // 16))))
    proj = rows @ rows.T
    comp = np.eye(m) - proj
    mu = np.diag(proj)
    counts = rng.integers(0, 100, size=m)
    weight = (proj * proj) @ counts + mu * counts
    equal(weight.sum(), 2 * mu @ counts)
    directions = (comp @ p.reshape(m, -1)).reshape(m, d, d)
    flat = directions.reshape(m, -1)
    equal(flat @ flat.conj().T, d * comp)
    assert np.max(np.linalg.eigvalsh((directions @ directions).sum(axis=0))) <= m + 1e-9
    return m


def near_pure(n):
    p = paulis(n)[1:]
    d = 2**n
    D = d - 1
    shift = np.roll(np.eye(D), 1, axis=0)
    clock = np.diag(np.exp(2j * np.pi * np.arange(D) / D))
    basis = []
    for a, b in product(range(D), repeat=2):
        if (a, b) >= ((-a) % D, (-b) % D):
            continue
        w = np.linalg.matrix_power(shift, a) @ np.linalg.matrix_power(clock, b)
        basis.extend(((w + w.conj().T) / 2, (w - w.conj().T) / (2j)))
    f = np.array(basis)
    assert len(f) == D * D - 1
    equal(f, f.conj().transpose(0, 2, 1))
    assert np.max(abs(np.linalg.eigvalsh(f))) <= 1 + 1e-9
    y = f.reshape(len(f), -1)
    equal(y @ y.conj().T, D * np.eye(len(f)) / 2)
    equal(np.trace(f, axis1=1, axis2=2), 0)
    a = np.zeros((d, d), complex)
    eps = 1 / (16 * d * np.log(np.e * d) ** 2)
    ref = 34 * eps * np.eye(d) / d
    ref[0, 0] += 1 - 34 * eps
    for j, phase in product(range(1, d), (1, 1j)):
        a.fill(0)
        a[j, 0] = phase
        a[0, j] = np.conjugate(phase)
        coeff = np.trace(p @ a, axis1=1, axis2=2) / d
        equal(abs(coeff).sum(), 1)
        equal((coeff @ p.reshape(d * d - 1, -1)).reshape(d, d), a)
        delta = eps * a
        assert min(np.linalg.eigvalsh(ref / 2 + delta)) >= -1e-12
        equal(abs(np.linalg.eigvalsh(delta)).sum() / 2, eps)
    return len(f), 2 * D


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    gen = np.random.default_rng(25122026)
    for n in (1, 2, 3, 4):
        m = projection(gen, n)
        print(
            "dimension",
            2**n,
            "basis",
            m,
            "traceless block and off-diagonal axes",
            near_pure(n) if n >= 3 else None,
        )
