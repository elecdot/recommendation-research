"""A shared product-direction decision on exact three-sign populations."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

SEED = 752687
BATCH = 2048
SETTINGS = [0., .0625, .125, .25, .5, .75, 1.25]
GAINS = [.03125, .0625, .125, .25, .375, .5, .75]
PHASES = ["adverse", "neutral", "favorable"]


def populations(t, d, phase):
    rows = np.array(list(product([-1., 1.], repeat=3)))
    f = rows.prod(axis=1)
    psi = np.c_[rows, rows*f[:, None]]
    # In the neutral case, every complementary pair's correlation is zero.
    signs = np.array(list(product([-1., 1.], repeat=3)))
    slots = [np.c_[signs, s * signs] for s in (-1, 1)]
    z = [slots[0], np.vstack(slots), slots[1]][phase]
    mu = np.sqrt(d/(BATCH-1))*z
    p = (1+t*f+mu@psi.T)/8
    assert p.min() > 0
    np.testing.assert_allclose(p @ psi, mu, atol=1e-14)
    np.testing.assert_allclose(p @ f, t, atol=1e-14)
    np.testing.assert_allclose(mu.mean(axis=0), 0., atol=1e-14)
    return p, psi


def rule(u, v):
    center = np.clip(u, -1, 1)
    radius = np.clip(v, 0, 1)
    slope = np.divide(center, radius, out=np.sign(center), where=radius>0)
    probability = .5*(1+np.clip(slope, -1, 1))
    return np.where(v>=1, .5, probability), np.where(v>=1, 0., center)


def estimates(y):
    # Shape = (repeats, markets, 6). No latent laws used in either statistic.
    z = y-y.mean(axis=1, keepdims=True)
    scale = (BATCH-1)*y.shape[1]/(y.shape[1]-1)
    stats = y*y + scale*z*z
    pairs = y[:, :, :3]*y[:, :, 3:] + scale*z[:, :, :3]*z[:, :, 3:]
    return pairs.mean(axis=(1,2)), stats.mean(axis=(1,2))-1


def run(markets, budget_index, gain_index, phase, repeats):
    d, t = SETTINGS[budget_index], GAINS[gain_index]
    p, psi = populations(t, d, phase)
    rng = np.random.default_rng([SEED, markets, budget_index, gain_index, phase])
    env = rng.integers(len(p), size=(repeats, markets))
    cnt = np.empty((*env.shape, 8))
    for j, law in enumerate(p):
        mask = env==j
        cnt[mask] = rng.multinomial(BATCH, law, int(mask.sum()))
    u, v = estimates(cnt @ psi / BATCH)
    for sample, expected in [(u, t+(phase-1)*d), (v, d)]:
        assert abs(sample.mean()-expected) < 6*sample.std(ddof=1)/np.sqrt(repeats)+1e-12
    prob, hat = rule(u, v)
    plug = np.where(u==0, .5, u>0)
    known, _ = rule(u, np.full_like(u, d))
    limit = rule(np.array([t+(phase-1)*d]), np.array([d]))[0][0]
    regret = t*(1-prob)
    return dict(n=BATCH, markets=markets, repeats=repeats,
                d=d, theta=t, phase=PHASES[phase],
                mean_u=u.mean(), mean_v=v.mean(),
                mae=abs(hat-t).mean(), pay_correct=prob.mean(),
                regret=regret.mean(), mc_se=regret.std(ddof=1)/np.sqrt(repeats),
                asymptotic_regret=t*(1-limit),
                worst_case_limit=min(1,d)/2, plugin_regret=t*(1-plug.mean()),
                known_bound_regret=t*(1-known.mean()), coin_regret=t/2)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("monitor.csv"))
    parser.add_argument("--repeats", type=int, default=256)
    args = parser.parse_args()
    with args.out.open("w", newline="") as handle:
        writer = None
        for b in [64, 512]:
            for i, d in enumerate(SETTINGS):
                for j in range(len(GAINS)):
                    for k in ([1] if d==0 else range(3)):
                        row = run(b, i, j, k, args.repeats)
                        if writer is None:
                            writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
                            writer.writeheader()
                        writer.writerow({key: (f"{val:.11g}" if isinstance(val,float) else val)
                                         for key, val in row.items()})
