"""Independent checks of the parity score and two Jester controls. Read-only."""

from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit, softmax


def check_score(k, sizes, theta=0.5, price=0.1):
    """Enumerate ordered samples, retaining all integers used by the decoder."""
    n = sum(sizes)
    atoms = np.array(list(product((-1, 1), repeat=k)))
    rows = atoms[np.indices((2**k,) * n).reshape(n, -1).T]
    weights = (1 + np.array([theta, -theta])[:, None, None] * rows.prod(axis=2)).prod(axis=2)
    weights /= 2 ** (k * n)
    np.testing.assert_allclose(weights.sum(axis=1), 1)
    left, right = np.triu_indices(k, 1)
    pairs = (rows[:, :, left] * rows[:, :, right]).sum(axis=1)
    singles = np.add.reduceat(rows, np.cumsum(sizes) - sizes, axis=1)
    table = np.column_stack([singles.reshape(len(rows), -1), pairs])
    _, first, index = np.unique(table, axis=0, return_index=True, return_inverse=True)
    pos, neg = (np.bincount(index, w) for w in weights)
    full = np.bincount(index, weights.min(axis=0)) / (pos + neg)
    prob = (pos + neg) / 2
    posterior = pos / (pos + neg)
    single_score = np.zeros(len(prob))
    for g, b in enumerate(sizes):
        block = singles[first, g]
        single_score += 2 * theta * b ** (1 - k) * block.prod(axis=1)
        # Conditional products from the coefficients of (1+x)^p(1-x)^(b-p).
        mult = np.asarray([comb(b, r) for r in range(b + 1)])
        means = np.asarray([
            [sum((-1)**(r-j) * comb(p, j) * comb(b-p, r-j) for j in range(r+1))
             for r in range(b+1)] for p in range(b+1)
        ]) / mult
        prod = means[(block + b) // 2].prod(axis=1)
        # Test the group density separately using the original ordered rows.
        _, label = np.unique(singles[:, g], axis=0, return_inverse=True)
        base = np.bincount(label)[label[first]] / len(rows)
        for sign, w in zip((1, -1), weights, strict=True):
            density = prod @ (mult * (sign * theta) ** np.arange(b + 1))
            observed = np.bincount(label, w)[label[first]] / base
            np.testing.assert_allclose(density, observed, rtol=0, atol=1e-12)

    features = np.column_stack([atoms, atoms[:, left] * atoms[:, right]])
    h = np.column_stack([rows[first].sum(axis=1), pairs[first]]) / np.sqrt(n)
    # Find the disjoint covers by direct search over subsets of features.
    labels = [frozenset([j]) for j in range(k)] + [
        frozenset(pair) for pair in zip(left, right, strict=True)
    ]
    m = (k + 1) // 2
    covers = [c for c in combinations(range(len(labels)), m)
              if sum(len(labels[j]) for j in c) == k
              and len(frozenset.union(*(labels[j] for j in c))) == k]
    pool = 2 * theta * n**(1 - m/2) * h[:, covers].prod(axis=2).sum(axis=1)
    if k < 5:
        pool /= 1 - theta**2
    gaussian = np.zeros_like(pool)
    for sign in (1, -1):
        p = (1 + sign * theta * atoms.prod(axis=1)) / len(atoms)
        cov = (features.T * p) @ features
        gaussian -= sign * (np.linalg.slogdet(cov)[1] +
                            ((h @ np.linalg.inv(cov)) * h).sum(axis=1)) / 2
    np.testing.assert_allclose(gaussian, pool if k < 5 else 0, atol=1e-12)
    estimate = expit(single_score + pool)
    skip = theta * np.minimum(posterior, 1 - posterior)
    pay = price + theta * full
    buy = theta * np.minimum(estimate, 1 - estimate) > price
    fallback = theta * np.where(estimate > .5, 1 - posterior,
                               np.where(estimate < .5, posterior, .5))
    loss = np.where(buy, pay, fallback)
    print("k, groups, tables, posterior MAE, optimal buy, estimated buy, excess loss",
          k, sizes, len(first), prob @ abs(estimate - posterior), prob @ (pay < skip),
          prob @ buy, prob @ (loss - np.minimum(pay, skip)))


def check_panel():
    """Fit the pairwise model by solving the moment equations, then replay all pairs."""
    directory = Path(__file__).resolve().parents[3] / "artifacts/collaborative-memory/aggregation"
    files = [directory / f"jester-{i}.npy" for i in (1, 2, 3)]
    assert [sha256(p.read_bytes()).hexdigest()[:16] for p in files] == [
        "b2070531870e11f4", "9dbe43dc5e6d0a1b", "0576cb0971b22115"
    ]
    original, test2, test3 = [(np.load(p) > 0).astype(float) for p in files]
    x = np.random.default_rng(20261201).permutation(original)[:16384]
    n, d = x.shape
    print("training patterns", len(np.unique(x, axis=0)))
    grid = np.array(list(product((0., 1.), repeat=d)))
    a, b = np.triu_indices(d, 1)

    def design(data):
        z = 2 * data - 1
        return np.column_stack([z, z[:, a] * z[:, b]])

    target = design(x).mean(axis=0)
    features = design(grid)

    def residual(params):
        p = softmax(features @ params)
        mean = p @ features
        return mean - target, (features.T * p) @ features - np.outer(mean, mean)

    fit = root(residual, np.zeros_like(target), jac=True, tol=1e-12)
    assert np.max(np.abs(fit.fun)) < 1e-12
    weights = softmax(features @ fit.x)
    empirical = np.einsum("ij,ik,il->jkl", x, x, x) / n
    model = np.einsum("i,ij,ik,il->jkl", weights, grid, grid, grid)
    p, q = x.mean(axis=0), x.T @ x / n
    zero_centered = (p[:, None, None] * q[None, :, :] + p[None, :, None] * q[:, None, :]
                     + p[None, None, :] * q[:, :, None] - 2 * np.einsum("i,j,k->ijk", p, p, p))
    triples = tuple(np.array(list(combinations(range(d), 3))).T)
    rates = {}
    policies = {}
    for name, third in [("ME", model), ("zero centered third", zero_centered), ("data", empirical)]:
        error = np.sqrt(np.mean((third[triples] - empirical[triples])**2))
        hits = [np.zeros(len(test2)), np.zeros(len(test3))]
        choices = []
        lowest = 1.
        for i, j in zip(a, b, strict=True):
            options = [v for v in range(d) if v not in (i, j)]
            u, v, w = q[i, options], q[j, options], third[i, j, options]
            masses = np.stack([p[options]-u-v+w, v-w, u-w, w])
            margin = np.asarray([1-p[i]-p[j]+q[i,j], p[j]-q[i,j], p[i]-q[i,j], q[i,j]])
            lowest = min(lowest, masses.min(), (margin[:, None] - masses).min())
            action = np.asarray(options)[masses.round(12).argmax(axis=1)]
            choices.append(action)
            for index, y in enumerate([test2, test3]):
                answers = (2*y[:, i] + y[:, j]).astype(int)
                hits[index] += y[np.arange(len(y)), action[answers]]
        rates[name] = [h / len(a) for h in hits]
        policies[name] = np.array(choices)
        print(name, "training triple RMSE, minimum triple cell and two test rates",
              error, lowest, [float(h.mean()) for h in rates[name]])
    for name in ("zero centered third", "data"):
        print(name, "changed contexts against ME", (policies[name] != policies["ME"]).sum())
        for file, (h, base) in enumerate(zip(rates[name], rates["ME"], strict=True), 2):
            diff = (h - base) * 1000
            print("volume, gain per thousand, paired SE", file, diff.mean(),
                  diff.std(ddof=1) / np.sqrt(len(diff)))


if __name__ == "__main__":
    for k, sizes in [(3, (2, 3)), (4, (2, 2)), (5, (1, 2))]:
        check_score(k, sizes)
    check_panel()
