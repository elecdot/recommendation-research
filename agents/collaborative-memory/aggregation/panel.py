"""Decisions given two gauge answers. The label is positive rating (>0)."""

from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax

ROOT = Path(__file__).resolve().parents[3] / "artifacts/collaborative-memory/aggregation"


def panel(part):
    return (np.load(ROOT / f"jester-{part}.npy") > 0).astype(float)


@lru_cache(None)
def space(d):
    return np.array(list(product([0., 1.], repeat=d)))


@lru_cache(None)
def triples(d):
    return np.array(list(combinations(range(d), 3))).T


def fit_maxent(second):
    """Max entropy on the cube from observed first/second moments alone."""
    d = len(second)
    i, j = np.triu_indices(d)
    z = 2 * space(d) - 1
    design = z[:, i] * z[:, j]
    diag = np.diag(second)
    target = 4*second[i, j] - 2*(diag[i] + diag[j]) + 1
    design[:, i == j] = z
    target[i == j] = 2*diag - 1

    def objective(params):
        logits = design @ params
        return logsumexp(logits) - params @ target, softmax(logits) @ design - target

    answer = minimize(objective, np.zeros_like(target), jac=True, method="L-BFGS-B",
                      options=dict(gtol=1e-11, ftol=1e-15, maxiter=1000))
    err = float(np.max(np.abs(answer.jac)))
    if err > 1e-6:
        raise ValueError(f"max-entropy moment discrepancy {err:g}")
    return softmax(design @ answer.x), err


def ising(second):
    prob, err = fit_maxent(second)
    d = len(second)
    return prob @ space(d)[:, triples(d)].prod(axis=1), err


def raw3(x):
    """Empirical triple moments; all d choose 3 coordinates only."""
    t = triples(x.shape[1])
    return np.array([np.sum(x[:, i]*x[:, j]*x[:, k]) for i, j, k in t.T])/len(x)


def tag3(second, counts, b):
    """Unbiased over random grouping conditional on the fixed original data."""
    n = np.broadcast_to(b, (len(counts),)).sum()
    if len(counts) < 3 or n < 3:
        raise ValueError("at least three groups required")
    b = np.broadcast_to(b, (len(counts),)).astype(float)
    mean = np.diag(second)
    u = counts - mean*b[:, None]
    correction = (n-b)*(n-2*b)/((n-1)*(n-2))
    weights = correction / b**2
    central = np.array([
        (u[:, i]*u[:, j]*u[:, k]) @ weights for i, j, k in triples(len(mean)).T
    ]) / np.sum(correction**2 / b)
    i, j, k = triples(len(mean))
    return (central + mean[i]*second[j, k] + mean[j]*second[i, k]
            + mean[k]*second[i, j] - 2*mean[i]*mean[j]*mean[k])


def tables(second, third):
    """Joint masses for every context and target. Return shape [contexts, d-2]."""
    d = len(second)
    a, b = np.triu_indices(d, 1)
    other = np.array([[i for i in range(d) if i not in (j, k)] for j, k in zip(a, b)])
    means = second.diagonal()
    cube = np.zeros((d, d, d))
    cube[tuple(triples(d))] = third
    i, j, k = np.sort(np.stack([a[:, None].repeat(d-2, axis=1),
                                b[:, None].repeat(d-2, axis=1), other]), axis=0)
    pos = cube[i, j, k]
    l = second[a[:, None], other]
    r = second[b[:, None], other]
    out = np.stack((means[other]-l-r+pos, r-pos, l-pos, pos), axis=1)
    return out.reshape(-1, d-2)


def tabulate(rows):
    return tables(rows.T @ rows / len(rows), raw3(rows))


def decisions(joint, mode):
    """All truth-independent decisions. Rounding resolves numerical ties by index."""
    mass = joint.round(12)
    if mode == "pair":
        i, j = np.triu_indices(mass.shape[1], 1)
        return np.where(mass[:, i] >= mass[:, j], i, j)
    if mode == "top":
        return np.argmax(mass, axis=1, keepdims=True)
    raise ValueError(mode)


def reward(mass, choice):
    """Expected positive rating, all history pairs equally weighted."""
    return np.take_along_axis(mass, choice, axis=1).mean(axis=1).sum() * 4 / len(mass)


def develop():
    rng = np.random.default_rng(20261201)
    x = panel(1)
    x = x[rng.permutation(len(x))]
    train, test = x[:16384], x[16384:]
    s = train.T @ train / len(train)
    me, err = ising(s)
    print("fit", len(train), "validation", len(test), "max_error", err)
    truth = tabulate(test)
    current = tabulate(train)
    baseline = tables(s, me)
    for mode in ("pair", "top"):
        ref = decisions(baseline, mode)

        def summarize(candidate):
            choice = decisions(candidate, mode)
            return np.array([reward(truth, choice), reward(current, choice),
                             (choice != ref).mean(),
                             np.abs(candidate-baseline).mean()])

        print(mode, "max entropy", summarize(baseline))
        print(mode, "rich", summarize(current))
        print(mode, "test oracle", summarize(truth))
        for b in (2, 4, 8, 16, 64):
            paths = {"tag": [], "sample": []}
            for i in range(24):
                y = train[rng.permutation(len(train))]
                counts = y.reshape(-1, b, x.shape[1]).sum(axis=1)
                paths["tag"].append(tag3(s, counts, b))
                paths["sample"].append(tag3(s, y[:len(counts)], 1))
            for name, data in paths.items():
                trial = np.stack([
                    [summarize(tables(s, me + t*(trip-me))) for trip in data]
                    for t in (0., .03, .1, .3, .6, 1.)
                ])
                print(name, b, np.round(trial[:, :, 0].mean(axis=1), 6))


if __name__ == "__main__":
    develop()
