"""Finite checks of the two archive mechanisms at k=5.

Only the simulator sees the five-bit profiles and the market parameters.
The estimation function takes fifteen counts and, where stated, the
deployed orientation bit and the public tie sign. No target labels.
"""

from argparse import ArgumentParser
import csv
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
from scipy.stats import binom


SEED = 6325418
D = 5
SINGLES = [(i,) for i in range(D)]
PAIRS = list(combinations(range(D), 2))
FEATURES = SINGLES + PAIRS
PARTS = [ix for ix in combinations(range(len(FEATURES)), 3)
         if sorted(i for j in ix for i in FEATURES[j]) == list(range(D))]
PARTS = np.asarray(PARTS)
assert PARTS.shape == (15, 3)


def verify_coefficients():
    # Graph contraction of two three-block partitions. For the first two
    # coefficients of H2, it suffices to count common blocks and components.
    null, info = [], []
    for pi in PARTS:
        for other in PARTS:
            labels = np.arange(D)
            for j in (*pi, *other):
                if j >= D:
                    u, v = FEATURES[j]
                    labels[labels == labels[u]] = labels[v]
            components = len(set(labels))
            if set(pi).isdisjoint(other):
                null.append(components)
            info.append(2**components)
    assert set(null) == {1} and len(null) == 120
    assert sum(info) == 720


def target(n, amplitude):
    """Exact gain on a new profile, with the sign chosen by a majority."""
    p = (1+amplitude)/2
    positive = binom.sf(n//2, n, p) + binom.pmf(n//2, n, p)/2
    return amplitude*(positive-0.5)


def crossed_score(sums, n):
    """2 H2 = A² - sum of first-derivative squares + ... for multilinear A."""
    m = len(sums)
    z = sums / np.sqrt(n)
    first = np.zeros((m, len(FEATURES)))
    second = np.zeros(m)
    a = np.zeros(m)
    for i, j, k in PARTS:
        a += z[:, i] * z[:, j] * z[:, k]
        first[:, i] += z[:, j] * z[:, k]
        first[:, j] += z[:, i] * z[:, k]
        first[:, k] += z[:, i] * z[:, j]
        # Two blocks specify the third uniquely, if they form a valid prefix.
        second += z[:, i]**2 + z[:, j]**2 + z[:, k]**2
    h2 = (a*a - (first**2).sum(axis=1) + second - len(PARTS))/2
    return h2


def estimators(sums, n, direction, public):
    """Input counts expressed as sign sums, or an invertible transform of a Gram."""
    h2 = crossed_score(sums, n)
    all_moment = (h2 - 60/n**2) / (180*(1-1/n)/n)
    z = sums[:, PARTS].astype(float)
    one = ((z[:, 0]**2 - n)/2).prod(axis=1) / comb(n, 2)
    t = z.prod(axis=2) / n
    all_value = direction * (t.mean(axis=1) - public) / 2
    disjoint = direction * (t[:, 0] - public) / 2
    naive = direction * t.mean(axis=1) / 2
    return np.column_stack([one, all_moment, disjoint, all_value, naive])


def pack(rng, n, markets, mixture):
    """Each machine word contains a coordinate of 64 independent profiles.

    Bit 1 denotes a negative sign. With a positive orientation the XOR of
    the columns has probability 5/16, 1/8 or 1/2 of a negative product.
    Reflect column 5 to assign independent, fair market orientations.
    """
    assert n % 64 == 0
    shape = (markets, n//64)

    def bits():
        return rng.bit_generator.random_raw(shape)

    x = [bits() for _ in range(4)]
    if mixture == "fixed":
        parity = bits() & (bits() | (bits() & bits()))
    elif mixture == "variable":
        active = rng.integers(4, size=(markets, 1)) == 0
        parity = np.where(active, bits() & bits() & bits(), bits())
    else:
        raise ValueError(mixture)
    parity = np.where(rng.integers(2, size=(markets, 1)), parity, ~parity)
    x.append(x[0] ^ x[1] ^ x[2] ^ x[3] ^ parity)

    def total(column):
        return n - 2*np.bitwise_count(column).sum(axis=1, dtype=np.int64)

    sums = np.column_stack([total(c) for c in x] + [total(x[i] ^ x[j]) for i, j in PAIRS])
    vote = np.sign(total(parity))
    public = 2*rng.integers(2, size=markets)-1
    return sums, np.where(vote == 0, public, vote), public


def simulate(n, archives, markets, mixture):
    # Each of the 'archives' independent replications comprises B='markets' markets.
    rng = np.random.default_rng([SEED, n, markets, int(mixture == "variable")])
    raw = np.empty((archives*markets, 5))
    for start in range(0, len(raw), 8192):
        end = min(len(raw), start+8192)
        y, s, u = pack(rng, n, end-start, mixture)
        raw[start:end] = estimators(y, n, s, u)
    estimates = raw.reshape(archives, markets, -1).mean(axis=1)
    if mixture == "variable":
        v = target(n, .75)/4
        tie = .25*binom.pmf(n//2, n, .875) + .75*binom.pmf(n//2, n, .5)
    else:
        v = target(n, .375)
        tie = binom.pmf(n//2, n, .6875)
    second = .375**2
    names = ("disjoint_m2", "joint_m2", "bit_disjoint", "bit_joint", "uncorrected")
    for a, label in enumerate(names):
        truth = second if a < 2 else v
        prediction = estimates[:, a]
        error = prediction-truth
        price = .140625
        wrong = np.mean((prediction >= price) != (truth >= price))
        yield dict(n=n, B=markets, archives=archives, prior=mixture, estimator=label,
                   target=truth, mean=prediction.mean(),
                   mean_se=prediction.std(ddof=1)/np.sqrt(archives),
                   bias_exact=tie/2 if a == 4 else 0.,
                   sd=prediction.std(ddof=1), mae=np.abs(error).mean(),
                   rmse=np.sqrt((error**2).mean()),
                   price_error=wrong if a>=2 else "")


def exact_deployment():
    """Verify the leave-one-out correction by exact rational binomial sums."""
    for n in range(2, 201, 2):
        for theta in (Fraction(0), Fraction(3, 8), Fraction(3, 4), Fraction(-7, 13)):
            p = (1+theta)/2
            prob = [comb(n, j)*p**j*(1-p)**(n-j) for j in range(n+1)]
            exact = theta * (sum(prob[n//2+1:])-sum(prob[:n//2]))/2
            audit = (sum(p0*abs(2*j-n) for j,p0 in enumerate(prob))/n - prob[n//2])/2
            assert exact == audit
            assert abs(float(exact)-target(n, float(theta))) < 1e-12


def rows(reps, scaled=False):
    for n in ((64, 256, 1024) if scaled else (64, 256, 1024, 4096)):
        for prior in ("fixed", "variable"):
            yield from simulate(n, reps, 16*n if scaled else 256, prior)


def write(path, data):
    data = list(data)
    with Path(path).open("w", newline="") as f:
        writer = csv.DictWriter(f, list(data[0]), lineterminator="\n")
        writer.writeheader()
        for row in data:
            writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v
                             for k,v in row.items()})


if __name__ == "__main__":
    args = ArgumentParser()
    args.add_argument("--reps", type=int, default=2048)
    args.add_argument("--scaled", action="store_true")
    args.add_argument("--out", default="finite.csv")
    opts = args.parse_args()
    verify_coefficients()
    exact_deployment()
    write(opts.out, rows(opts.reps, opts.scaled))
