"""Out-of-sample pricing of the one-bit option in paper.tex.

A separate bit-packed sampler and new seeds. The selected score sees
only count tables. Fresh binary outcomes are integrated exactly.
"""

from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit, ndtr

from exact import write_csv
from parity import THETA, limiting_accuracy, score
from tables import masks


SEED = 871528
PRICE = .10
REPS = 8192


def limit(k, tau, price=PRICE, theta=THETA):
    """CDF of log likelihood under +theta by inversion or ordinary normal."""
    if k >= 5 and tau == 0:
        return .5, 1., 0.

    def cdf(x):
        if k >= 5:
            return ndtr((x-2*theta**2*tau)/(2*theta*np.sqrt(tau)))
        a, b = theta/(1-theta), theta/(1+theta)

        def fun(t):
            if t == 0:
                return 3*(a-b) + 2*theta**2*tau - x
            cf = (1-2j*t*a)**(-1.5) * (1+2j*t*b)**(-1.5)
            cf *= np.exp(2*theta**2*tau*(1j*t-t*t) - 1j*t*x)
            return cf.imag/t
        return 0.5 - quad(fun, 0, np.inf, epsabs=1e-9, limit=1000)[0]/np.pi
    radius = np.log((theta-price)/price)
    err = cdf(0)
    np.testing.assert_allclose(err, 1-limiting_accuracy(k, theta, tau), atol=1e-7)
    left = cdf(-radius)
    buy = cdf(radius)-left
    gain = min(theta*err, price) - theta*left - price*buy
    return err, buy, gain


def counts(k, n, b, rng, reps):
    if THETA != 0.5:
        raise ValueError("The packed sampler requires THETA = 0.5 (one-quarter flip rate)")
    assert n%64 == 0 and n%b == 0 and (b%8 == 0 or b == 4)
    words = rng.bit_generator.random_raw((k+1, reps, n//64))
    parity = words[-2] & words[-1]  # flip with probability 1/4 under +theta
    words[k-1] = np.bitwise_xor.reduce(words[:k-1], axis=0) ^ parity
    raw_sum = n - 2*np.bitwise_count(parity).sum(axis=1, dtype=np.int64)
    full = np.sign(raw_sum)  # integrate fair ties
    totals = []
    single = []
    for s in masks(k, 2):
        sign = np.bitwise_xor.reduce([words[j] for j in range(k) if s >> j & 1])
        total = n - 2*np.bitwise_count(sign).sum(axis=1, dtype=np.int64)
        totals.append(total)
        if s.bit_count() == 1:
            small = sign.view(np.uint8)
            if b == 4:
                groups = np.stack([np.bitwise_count(small & 15),
                                   np.bitwise_count(small >> 4)], axis=2)
                groups = groups.reshape(reps, -1).astype(np.int64)
            else:
                groups = np.bitwise_count(small).reshape(reps, n//b, b//8)
                groups = groups.sum(axis=2, dtype=np.int64)
            single.append(b-2*groups)
            assert np.array_equal(single[-1].sum(axis=1), total)
    return np.stack(single, axis=2), np.stack(totals, axis=1), full


def price(k, n, g):
    rng = np.random.default_rng([SEED,k,n,g])
    b = n//g
    data = []
    for _ in range(REPS//128):
        single, total, full = counts(k, n, b, rng, 128)
        # Counts only. Pooled products may exceed the int64 range in extensions.
        pooled, local = score(single.astype(float), total.astype(float), b, THETA)
        logodds = pooled+local
        forecast = THETA*expit(-np.abs(logodds))
        buy = forecast > PRICE
        simple = np.sign(logodds)
        drop_loss = (full-simple)*(THETA/2)
        disagreement = (1-full*simple)/2
        harm = (disagreement+drop_loss)/2
        benefit = (disagreement-drop_loss)/2
        save_skip = buy*(drop_loss-PRICE)
        save_buy = (~buy)*(PRICE-drop_loss)
        data.append(np.column_stack([forecast,buy,drop_loss,harm,benefit,
                                     save_skip,save_buy]))
    a = np.vstack(data)
    assert len(a) == REPS
    vals = a.mean(axis=0)
    errors = a.std(axis=0, ddof=1) / np.sqrt(REPS)
    tau = g * b**(2-k)
    err, frequency, gain = limit(k, tau)
    return dict(k=k,n=n,groups=g,b=b,tau=tau,reps=REPS,cost=PRICE,
                forecast=vals[0],buy=vals[1],actual=vals[2],harm=vals[3],
                benefit=vals[4],vs_skip=vals[5],vs_skip_se=errors[5],
                vs_buy=vals[6],vs_buy_se=errors[6],
                limit_value=THETA*err,limit_buy=frequency,limit_margin=gain)


def cases():
    for k,n in ((3,65536),(4,32768),(5,65536)):
        critical = round(n**((k-2)/(k-1)))
        for g in (1,critical//4,critical,2*critical,4*critical):
            yield price(k,n,g)


if __name__ == "__main__":
    write_csv(Path("selective.csv"), cases())
    for k in (3,4,5):
        if THETA * limit(k,0)[0] <= PRICE:
            best = 0.
        else:
            best = brentq(lambda t: THETA * limit(k,t)[0] - PRICE,0,100)
        print(k, best, limit(k,best))
