"""Test the residue audit and one-bit purchase timing without observing later rewards.

The finite example uses all 52,360 unordered samples at n=4. The large
example represents only the two fixed, strictly positive magnitudes in
the manuscript. It can therefore use the common leave-one-out estimate
of V_n rather than four separate residue audits. Only the evaluation
and known-law comparators have access to the latent parameters.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import ceil, comb, factorial, prod
from pathlib import Path

import numpy as np
from scipy.stats import binom

from experiment import FEATURES, PAIRS, PARTS, target, write

SEED = 867192
PRICE = .25
LIGHT, HEAVY = .25, .75
K = 5


def residue(y, n):
    # Recover the number of positive row products mod 4, using only the table.
    negative = (n-y[:, :K])//2
    pair_sum = 0
    for idx, (a, b) in enumerate(PAIRS):
        pair_sum += (n-y[:, a]-y[:, b]+y[:, idx+K])//4
    return (n-negative.sum(axis=1)+2*pair_sum) % 4


def exact():
    rows = np.array(list(product((-1, 1), repeat=K)))
    table = np.stack([rows[:, s].prod(axis=1) for s in FEATURES], axis=1)
    n = 4
    h = np.array(list(combinations_with_replacement(range(2**K), n)))
    y = table[h].sum(axis=1)
    plus = ((rows.prod(axis=1)[h]+1)//2).sum(axis=1)
    np.testing.assert_array_equal(residue(y, n), plus % 4)
    valid = 0
    mixed = {}
    # Uniform mixture over both signs and both magnitudes, prior mass 1/4 each.
    # The common denominator for the profile probability is 128^n.
    # Integer scaled numerators for p, E theta S/2, and E theta/2.
    for data, row, j in zip(h, y, plus, strict=True):
        w = factorial(n) // prod(factorial(v) for v in Counter(data).values())
        cell = mixed.setdefault(tuple(row), [0, 0, 0])
        for s in (-3, -1, 1, 3):
            mass = w*int(4+s)**int(j)*int(4-s)**(n-int(j))
            cell[0] += mass*8
            cell[1] += mass*s*int(np.sign(2*j-n))
            cell[2] += mass*s
        valid += w
    assert valid == 32**n and len(h)==comb(35,4)==52360
    den = 32*128**n
    assert sum(m[0] for m in mixed.values())==den
    # Use positive cost 1/8 in this small example.
    gains = [(a-m//8, abs(b)) for m, a, b in mixed.values()]
    after = sum(max(pair) for pair in gains)
    before = max(sum(values) for values in zip(*gains))
    assert after > before
    print("n=4 histograms, tables, exact early and late surpluses",
          len(h), len(mixed), Fraction(int(after), den), Fraction(int(before), den))


def odds_coefficients(n, k, r):
    # Taylor-expand (t-1)/(t+1) through order k-1 at j/(n-j).
    coef = np.zeros(n+1)
    for j in range(n+1):
        if j/n < 1/16 or j/n > 15/16 or j % 4 != r or j+k-1>n:
            continue
        sign = np.sign(2*j-n)
        t0 = j/(n-j)
        coef[j] += sign
        for l in range(k):
            beta = -2*(-1)**l/(1+t0)**(l+1)
            for a in range(l+1):
                ratio = comb(n,j)/comb(n,j+a)
                coef[j+a] += sign * beta * comb(l,a) * (-t0)**(l-a) * ratio
    return coef


def verify_odds():
    theta = np.linspace(-.75,.75,301)
    for n in [128, 512, 2048]:
        j = np.arange(n+1)
        mass = binom.pmf(j[None, :], n, (1+theta[:, None])/2)
        for r in range(4):
            q = np.sign(2*j-n)*(j%4==r)
            answer = theta*(mass@q)
            weights = odds_coefficients(n, 4, r)
            errors = np.abs(mass@weights-answer)
            lo, hi = ceil(n/16), int(15*n/16)
            # Direct Taylor polynomial and discarded binomial tails.
            p = (1+theta)/2
            odds = p/(1-p)
            denom = n-j[lo:hi+1]
            at = j[lo:hi+1]/denom
            a = (odds[:,None]-at[None,:])/(1+at[None,:])
            poly = 1-2*(1-a+a*a-a**3)/(1+at)
            test = (mass[:,lo:hi+1]*poly)@q[lo:hi+1]
            np.testing.assert_allclose(test, mass@weights, atol=1e-12)
            print("odds audit n, K, residue, max |coefficient| and max grid error",
                  n, 4, r, max(abs(weights)), max(errors))


def market_batch(n, count, rng, heavy_prob):
    shape = (count, n//64)
    def draw():
        return rng.bit_generator.random_raw(shape)
    heavy = rng.random(count)<heavy_prob
    positive = rng.integers(2, size=count).astype(bool)
    # Bit 1 means a negative sign. Negative products have probability 1/8
    # (heavy) or 3/8 (light), before reflection.
    p = draw()
    q = draw()
    r = draw()
    parity = np.where(heavy[:, None], p&q&r, p&(q|r))
    parity = np.where(positive[:, None], parity, ~parity)
    cols = [draw() for _ in range(4)]
    cols.append(cols[0]^cols[1]^cols[2]^cols[3]^parity)
    def total(x):
        return n-2*np.bitwise_count(x).sum(axis=1,dtype=np.int64)
    y = np.stack([total(c) for c in cols]+[total(cols[i]^cols[j]) for i,j in PAIRS],
                 axis=1)
    vote = total(parity)
    assert np.array_equal(residue(y,n), ((n+vote)//2)%4)
    az = y[:, PARTS].prod(axis=2).sum(axis=1)
    theta = np.where(heavy, HEAVY, LIGHT)*np.where(positive, 1, -1)
    return az, np.sign(vote)*theta/2-PRICE, theta*np.sign(az)/2


def test_timing(n, reps, batch=4096):
    # B rounds, l=rnd(sqrt(B/w)) initial audits. Both arms below charge
    # their audit rounds, which deploy the fair fallback at price c.
    b = n*n
    l = ceil(n**1.25)
    lv, lm = l//2, l-l//2
    v0, v1 = target(n, LIGHT), target(n, HEAVY)
    v = PRICE+.375/np.sqrt(n)
    heavy_prob = (v-v0)/(v1-v0)
    assert 0 < heavy_prob < 1
    m2 = (1-heavy_prob)*LIGHT**2+heavy_prob*HEAVY**2
    # Exact expected recommendation probability averaged over the audit bits.
    # V estimator is Bin(lv, .5+V_n)/lv-.5 by randomized leave-one-out.
    # M2 estimator is 2 Bin(lm, (1+M2)/2)/lm-1 from R_1 R_2.
    js = np.arange(lm+1)
    m_prob = binom.pmf(js,lm,(1+m2)/2)
    # For each number of positive V bits the cutoff on |A| is a simple
    # threshold. Instead of an lv by lm matrix of shared probabilities,
    # restrict to a high-probability box and verify its captured mass.
    def grid(trials, p):
        x = np.arange(trials+1)
        prob = binom.pmf(x, trials, p)
        keep = prob>1e-16
        return x[keep], prob[keep]
    x, xp = grid(lv, .5+v)
    k, kp = grid(lm, (1+m2)/2)
    # The integer |A(Y)| must be STRICTLY smaller than
    # n² lm (4x-3lv) / [2 lv (2k-lm)] for a positive slope.
    # Avoid rounding a boundary up or down. The default inputs fit int64.
    assert PRICE==.25 and 4*lm*lv*n*n < 2**63
    numerator = (lm*n*n)*(4*x[:,None]-3*lv)
    denominator = 2*lv*np.maximum(2*k[None,:]-lm, 0)
    cuts = (numerator-1)//np.maximum(denominator, 1)
    cuts = np.where(denominator>0, cuts, np.where(numerator>0,16*n**3,-1))
    order = np.argsort(cuts.ravel())
    sorted_cut = cuts.ravel()[order]
    prob = np.outer(xp,kp).ravel()[order]
    assert abs(prob.sum()-1)<1e-10 and abs(m_prob.sum()-1)<1e-10
    survival = np.r_[np.cumsum(prob[::-1])[::-1],0.]

    def freq(absolute_integer):
        return survival[np.searchsorted(sorted_cut,absolute_integer,side="left")]

    known_cut = 2*n*n*(v-PRICE)/m2
    assert abs(known_cut-round(known_cut)) > 1e-10 * max(1, abs(known_cut))
    rng = np.random.default_rng([SEED,n])
    out = []
    for start in range(0, reps, batch):
        size = min(reps-start,batch)
        az, paid, free = market_batch(n, size, rng, heavy_prob)
        az = np.abs(az)
        early = freq(az)
        fixed = np.full(size, v-PRICE)
        # Integrate the prospective action over independent training archives.
        # The full-information vote and hidden theta are evaluation quantities.
        policy = early*paid+(1-early)*free
        policy = (1-l/b)*policy-l/b*PRICE
        known = np.where(az<known_cut,paid,free)
        out.append(np.column_stack((az,paid,free,known,policy,early,
                                   policy-free,policy-fixed)))
    values = np.concatenate(out)
    means = values.mean(axis=0)
    ses = values.std(axis=0, ddof=1)/np.sqrt(reps)
    assert abs(means[1]-(v-PRICE))<=6*ses[1]+1e-10
    return dict(n=n,B=b,markets=reps,first_audits=l,prob_heavy=heavy_prob,
                m2=m2,always_pay=v-PRICE,free=means[2],free_se=ses[2],
                known_threshold=means[3],known_se=ses[3],adaptive=means[4],
                adaptive_se=ses[4],purchase_rate_after_audit=means[5],
                versus_free=means[6],versus_free_se=ses[6],
                versus_pay=means[7],versus_pay_se=ses[7])


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--reps",type=int,default=524288)
    parser.add_argument("--out",type=Path,default=Path("timing.csv"))
    args=parser.parse_args()
    exact()
    verify_odds()
    write(args.out,[test_timing(n,args.reps) for n in (64,256,1024,4096)])
