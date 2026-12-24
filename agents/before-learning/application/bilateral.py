"""Counterfactual lookup permission. Query up to two entries in each direction.

Inputs a,b are probabilities used to choose. The control uses the independent
Bernoulli model. The second returned number evaluates the resulting rule on a
fixed table x,z, never used to break a tie. This can read the reverse bit first.
"""

import numpy as np


def maximize(p, y):
    """Uniform mixing at ties, along the last dimension."""
    best = p.max(axis=-1, keepdims=True)
    ties = np.isclose(p, best, rtol=0, atol=1e-12)
    return best[..., 0], np.where(ties, y, 0.0).sum(axis=-1) / ties.sum(axis=-1)


def second_side(a, b, x, z):
    """For every first query on side A, optimize the rest of the experiment."""
    n = len(a)
    assert n >= 2 and len(b) == len(x) == len(z) == n
    ids = np.arange(n)
    i, j, k = ids[:, None, None], ids[None, :, None], ids[None, None, :]
    unused = (k != i) & (k != j)
    # If both questions are for the same pair, one whole pair remains.
    rest = np.where(ids[:, None] != ids, a * b, -np.inf)
    same_p, same_y = maximize(rest, np.broadcast_to(x * z, rest.shape))

    # Given a result on one side, spend one question to decide whether to
    # try the second side on an untested candidate or on an existing yes.
    def switch(u, first, other, r, s, earlier):
        incumbent = u * other[earlier]
        old = u * s[earlier]
        try_new = (other[k] > incumbent + 1e-12) + 0.5 * np.isclose(
            other[k], incumbent, rtol=0, atol=1e-12
        )
        value = incumbent + first[k] * np.maximum(0, other[k] - incumbent)
        result = old + r[k] * try_new * (s[k] - old)
        return np.where(unused, value, -np.inf), np.broadcast_to(result, unused.shape)

    pred, actual = [], []
    for u in (0, 1):
        ps, ys = [], []
        for v in (0, 1):
            # After A_i=u and B_j=v, finish both open options, or try
            # one new question before choosing where to spend the last.
            keep_p = 1 - (1 - u * b[i]) * (1 - v * a[j])
            keep_y = 1 - (1 - u * z[i]) * (1 - v * x[j])
            ak, ay = switch(u, a, b, x, z, i)
            bk, by = switch(v, b, a, z, x, j)
            p, y = maximize(
                np.concatenate([keep_p, ak, bk], axis=-1),
                np.concatenate([keep_y, ay, by], axis=-1),
            )
            p[ids, ids] = 1.0 if u * v else same_p
            y[ids, ids] = 1.0 if u * v else same_y
            ps.append(p)
            ys.append(y)
        p, y = maximize((1 - b) * ps[0] + b * ps[1], (1 - z) * ys[0] + z * ys[1])
        pred.append(p)
        actual.append(y)
    return (1 - a) * pred[0] + a * pred[1], (1 - x) * actual[0] + x * actual[1]


def optimum(a, b, x, z):
    first = second_side(a, b, x, z)
    reverse = second_side(b, a, z, x)
    return maximize(
        *(np.concatenate(pair) for pair in zip(first, reverse, strict=True))
    )
