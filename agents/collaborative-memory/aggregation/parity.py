"""A test calculated from released counts, checked against fixed alternatives.

Simulate either of two parity populations using symmetry. The reflected
population negates every score, so success under +theta is the equal-prior
accuracy, with randomized ties integrated rather than drawn.
"""

import argparse
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import betainc, ndtr
from scipy.stats import chi2

from exact import write_csv
from tables import masks


THETA = 0.5
SEED = 20261219
DEFAULT_REPS = 8192


def limiting_accuracy(k, theta, tau):
    """Integrate the two independent limiting likelihood contributions."""
    if k >= 5:
        return float(ndtr(theta * np.sqrt(tau)))
    if not tau:
        return float(betainc(1.5, 1.5, (1 + theta)/2))
    # Conditional on the normal shift, evaluate the CDF of a difference
    # of two independent scaled chi-square(3) variables by Fourier inversion.
    # Under +theta the log odds are A X - B Y + N(2 theta² tau, 4 theta² tau).
    a, b = theta/(1-theta), theta/(1+theta)

    def integrand(u):
        if u == 0:
            return 3*(a-b) + 2*theta**2*tau
        cf = (1-2j*u*a)**(-1.5) * (1+2j*u*b)**(-1.5)
        cf *= np.exp(2*theta**2*tau*(1j*u-u*u))
        return cf.imag / u

    return 0.5 + quad(integrand, 0, np.inf, epsabs=1e-11)[0]/np.pi


def integrate_again(theta, tau):
    """Independent check by conditioning on the sum of the two chi-squares."""
    # The ratio has a beta(3/2,3/2) law conditional on the sum.
    # Integrate conditional accuracy by a beta density and a chi-square density.
    if not tau:
        return betainc(1.5, 1.5, (1 + theta)/2)

    def given_sum(total):
        def given_ratio(r):
            odds = total * (r/(1-theta) - (1-r)/(1+theta))
            z = (odds + 2*theta*tau)/(2*np.sqrt(tau))
            return ndtr(z) * 8/np.pi * np.sqrt(r*(1-r))
        return quad(given_ratio, 0, 1, epsabs=1e-9)[0] * chi2.pdf(total, 6)

    return quad(given_sum, 0, np.inf, epsabs=1e-8)[0]


@lru_cache(None)
def patterns(k):
    signs = np.array(list(product((-1, 1), repeat=k)), dtype=np.float64)
    features = tuple(masks(k, 2))
    matrix = np.stack([
        np.prod(signs[:, [j for j in range(k) if m >> j & 1]], axis=1)
        for m in features
    ], axis=1)
    return signs, matrix


@lru_cache(None)
def partitions(k):
    """Minimum disjoint covers, one term per partition into pairs and at most one singleton."""
    idx = {mask: i for i, mask in enumerate(masks(k, 2))}

    def matches(remaining, use_single):
        if not remaining:
            yield ()
            return
        i = remaining & -remaining
        left = remaining ^ i
        if use_single:
            for rest in matches(left, False):
                yield (idx[i], *rest)
        while left:
            j = left & -left
            for rest in matches(remaining ^ i ^ j, use_single):
                yield (idx[i | j], *rest)
            left ^= j

    return np.array(list(matches((1 << k) - 1, k % 2)))


def score(single, total, b, theta):
    """Read only group single sums and pooled sums of signs and pair products."""
    k = single.shape[-1]
    n = b*single.shape[1]
    local = 2*theta*np.prod(single/np.sqrt(b), axis=-1).sum(axis=1)*b**(1-k/2)
    # For k ≥ 5 the pooled term vanishes in the limit. We include a
    # finite-size term from the first nonmatching cumulant.
    terms = np.prod(total[:, partitions(k)], axis=-1)
    global_score = 2*theta * terms.sum(axis=1) / n**((k+1)//2 - 1)
    if k in (3, 4):
        global_score /= 1-theta**2
    return global_score, local


def success(values):
    return (values > 0).astype(float) + 0.5*(values == 0)


def run(k, n, groups, reps, theta):
    assert n % groups == 0
    b = n // groups
    rng = np.random.default_rng([SEED, k, n, groups])
    signs, matrix = patterns(k)
    p = (1 + theta*np.prod(signs, axis=1))/(2**k)
    obs = np.empty((reps, 3))
    width = max(1, (1 << 18) // groups)
    for start in range(0, reps, width):
        end = min(reps, start + width)
        cells = rng.multinomial(b, p, (end-start, groups))
        single = cells @ matrix[:, :k]
        total = cells.sum(axis=1) @ matrix
        pooled, local = score(single, total, b, theta)
        obs[start:end] = success(np.column_stack((pooled, local, pooled+local)))
    avg = obs.mean(axis=0)
    ses = obs.std(axis=0, ddof=1)/np.sqrt(reps)
    tau = groups * b**(2-k)
    return dict(k=k, n=n, groups=groups, b=b, theta=theta, reps=reps, tau=tau,
                pooled=avg[0], pooled_se=ses[0], local=avg[1], local_se=ses[1],
                joint=avg[2], joint_se=ses[2],
                limit_pooled=limiting_accuracy(k, theta, 0),
                limit_local=ndtr(theta*np.sqrt(tau)),
                limit_joint=limiting_accuracy(k, theta, tau),
                joint_hit=0.5+theta*(avg[2]-0.5))


def cases(k, reps=DEFAULT_REPS, theta=THETA, scale=1):
    if k in (3, 4, 5):
        bases = {3: [16, 64, 256], 4: [8, 16, 32], 5: [4, 8, 16]}[k]
        for m in bases:
            m *= scale
            n = m**(k-1)
            critical = m**(k-2)
            for groups in [1, critical//4, critical, critical*4]:
                yield run(k, n, groups, reps, theta)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("k", type=int, choices=[3, 4, 5])
    parser.add_argument("--reps", type=int, default=DEFAULT_REPS)
    parser.add_argument("--scale", type=int, default=1)
    parser.add_argument("--output", type=Path)
    opt = parser.parse_args()
    dest = opt.output or Path(f"parity-{opt.k}.csv")
    if opt.k < 5:
        k = opt.k
        for tau in (4.0**(1-k), 1., 4.0**(k-1)):
            val = integrate_again(THETA, tau)
            np.testing.assert_allclose(val, limiting_accuracy(k, THETA, tau), atol=1e-7)
    write_csv(dest, cases(opt.k, opt.reps, scale=opt.scale))
