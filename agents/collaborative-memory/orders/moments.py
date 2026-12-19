"""Public-moment fits and private three-way corrections. No data access here."""
from itertools import combinations, permutations, product

import numpy as np


def pairs(n):
    return list(combinations(range(n), 2))


def matchings(items):
    if not items:
        yield ()
        return
    a, *rest = items
    for b in rest:
        for others in matchings(tuple(x for x in rest if x != b)):
            yield ((a, b),) + others


def signs(orders):
    """+1 if the lower identifier is preferred. Use int64 for exact counts."""
    pos = np.argsort(orders, axis=1)
    a, b = np.array(pairs(pos.shape[1])).T
    return 2 * (pos[:, a] < pos[:, b]).astype(np.int64) - 1


FOODS = list(combinations(range(10), 6))
SIX = np.array([[pairs(10).index(e) for e in combinations(u, 2)] for u in FOODS])
LOCAL = np.array([[pairs(6).index(e) for e in m] for m in matchings(range(6))])
BLOCK = SIX[:, LOCAL].reshape(-1, 3)
NB = len(BLOCK)
NQ = NB * 3
CONTEXT = np.array(list(product((-1, 1), repeat=2)))
ATOM = np.array(list(product((-1, 1), repeat=3)))
CROSS = ATOM.prod(axis=1)
OBS = np.array([[1, 2], [0, 2], [0, 1]])
UNIFORM = signs(np.array(list(permutations(range(6)))))
I, J = np.array(pairs(15)).T
FEATURE = np.column_stack([UNIFORM, UNIFORM[:, I] * UNIFORM[:, J]])
TRIP = UNIFORM[:, LOCAL].prod(axis=2)
OFFSET = FEATURE.mean(axis=0)
# Redundancies are exact because every atom is a transitive ranking.
CENTERED = FEATURE - OFFSET
EIGEN, VECTORS = np.linalg.eigh(CENTERED.T @ CENTERED / 720)
KEEP = EIGEN > 1e-8
BASIS = VECTORS[:, KEEP] / np.sqrt(EIGEN[KEEP])
DESIGN = CENTERED @ BASIS


def table(x):
    """The symmetric matrix of positive conjunction counts including singles."""
    positive = (x + 1) // 2
    return positive.T @ positive


def unpack(n, gram):
    single = 2 * np.diag(gram) - n
    double = 4 * gram - n - single[:, None] - single[None, :]
    return single, double


def private_count(x):
    """Counts of three positives. Only Full and gain measurements use these."""
    z = (x + 1) // 2
    a, b, c = BLOCK.T
    out = np.empty(NB, np.int64)
    for i in range(0, NB, 128):
        s = slice(i, i + 128)
        out[s] = (z[:, a[s]] * z[:, b[s]] * z[:, c[s]]).sum(axis=0)
    return out


def low(n, gram, smooth=False):
    """First and second moments on the disjoint matches in lexicographic order."""
    s, d = unpack(n, gram)
    # The six-item uniform ranking has zero moments for these disjoint edges.
    cross = d[BLOCK[:, :, None], BLOCK[:, None, :]]
    if smooth:
        cross = cross + np.eye(3)
    return s[BLOCK] / (n + int(smooth)), cross / (n + int(smooth))


def high(n, gram, count111, smooth=False):
    s, d = unpack(n, gram)
    a, b, c = BLOCK.T
    return (
        8 * count111 - n - s[BLOCK].sum(axis=1) - d[a, b] - d[a, c] - d[b, c]
    ) / (n + int(smooth))


def masses(m1, m2, m3):
    """Return context mass and signed target joint mass, [match,target,context]."""
    x, y = CONTEXT.T
    t, (a, b) = np.arange(3), OBS.T
    ctx = (
        1 + m1[:, a, None] * x + m1[:, b, None] * y + m2[:, a, b, None] * (x * y)
    ) / 4
    joint = (
        m1[:, :, None] + m2[:, t, a, None] * x + m2[:, t, b, None] * y
        + m3[:, None, None] * (x * y)
    ) / 4
    return ctx, joint


def choose(joint):
    return np.where(joint >= -1e-10, 1, -1).astype(np.int8)


def me3(m1, m2):
    """Univariate concave dual condition on each of the 3,150 intervals."""
    i, j = np.array(pairs(3)).T
    phi = np.column_stack((ATOM, ATOM[:, i] * ATOM[:, j]))
    target = np.column_stack((m1, m2[:, i, j]))
    base = 1 + target @ phi.T
    lo = -base[:, CROSS > 0].min(axis=1)
    hi = base[:, CROSS < 0].min(axis=1)
    assert np.all(hi > lo)
    for _ in range(60):
        mid = (lo + hi) / 2
        delta = np.log(np.maximum(base + mid[:, None] * CROSS, 1e-300)) @ CROSS
        lo, hi = np.where(delta < 0, mid, lo), np.where(delta >= 0, mid, hi)
    w = (base + mid[:, None] * CROSS) / 8
    assert np.all(w > 0)
    err = float(np.max(np.abs(w @ phi - target)))
    stationarity = float(np.max(np.abs(np.log(w) @ CROSS)))
    assert err < 1e-6 and stationarity < 1e-6
    return mid, dict(me3_moment=err, me3_log_contrast=stationarity)


def distribution(target):
    """Damped Newton for the minimal exponential family over 720 rankings."""
    t = (target - OFFSET) @ BASIS
    beta = np.zeros_like(t)

    def objective(b):
        score = DESIGN @ b
        center = score.max()
        weight = np.exp(score - center)
        value = np.log(weight.sum()) + center - b @ t
        return value, weight / weight.sum()

    obj, p = objective(beta)
    for it in range(101):
        err = float(np.max(np.abs(p @ FEATURE - target)))
        if err < 1e-12:
            return p, err, it
        avg = p @ DESIGN
        z = DESIGN - avg
        hess = (z.T * p) @ z
        grad = avg - t
        step = np.linalg.solve(hess, grad)
        # When the decrease is below machine precision, use a full Newton step.
        decrement = grad @ step
        for power in range(48):
            factor = 2.0 ** -power
            candidate = beta - factor * step
            val, q = objective(candidate)
            if val <= obj - 0.1 * factor * decrement or decrement < 1e-13:
                beta, obj, p = candidate, val, q
                break
        else:
            raise RuntimeError(f"line search failed at {err=}")
    raise RuntimeError(f"ME6 did not converge at {err=}")


def me6(n, gram):
    single, double = unpack(n, gram)
    # Include the true uniform permutation contribution for overlapping pairs.
    target = (np.column_stack((single[SIX], double[SIX[:, I], SIX[:, J]])) + OFFSET) / (n + 1)
    triples, errs, iterations = [], [], []
    for row in target:
        p, e, it = distribution(row)
        assert e < 1e-6
        triples.append(p @ TRIP)
        errs.append(e)
        iterations.append(it)
    return np.ravel(triples), dict(me6_moment=max(errs), me6_steps=max(iterations))


def fit(x, controls=True):
    """All positive counts live only for this training call."""
    n, gram = len(x), table(x)
    first, second = low(n, gram, smooth=True)
    t6, accuracy = me6(n, gram)
    true = high(n, gram, private_count(x), smooth=True)
    triples = dict(me6=t6, full=true)
    if controls:
        t3, check = me3(first, second)
        accuracy.update(check)
        triples.update(me3=t3, zero=np.zeros(NB))
    joint = {}
    for name, t in triples.items():
        _, joint[name] = masses(first, second, t)
    # The linear control uses the observed moments, without a pseudo-ranking.
    if controls:
        joint["zero"] *= (n + 1) / n
    actions = {k: choose(v) for k, v in joint.items()}
    if controls:
        actions["single"] = np.repeat(choose(first)[:, :, None], 4, axis=2)
    return actions, joint, accuracy


def empirical(x):
    n, gram = len(x), table(x)
    return masses(*low(n, gram), high(n, gram, private_count(x)))


def expected(weight, joint):
    """Change in expected hits conditional on block, averaged over three targets."""
    return (weight * joint).sum(axis=(1, 2)) / 3
