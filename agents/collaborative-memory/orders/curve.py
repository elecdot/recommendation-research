"""What must a log remember in order to replay evidence at other prices?"""
import argparse
import json
import math
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import numpy as np

import moments as m
import study as s

PATTERNS = [q for q in combinations(range(9), 4) if min(np.diff(q)) > 1]
BITS = np.array(list(product([0, 1], repeat=4)))
COEFF = 1 - 2 * (BITS.sum(axis=1) % 2)
BOUND = 164


class Gain:
    def __init__(self, p):
        a, b = p["projected"], p["me6"]
        assert np.any(a != b, axis=2).sum() == BOUND
        delta = s.hit_table(a) - s.hit_table(b)
        keep = np.any(delta != 0, axis=1)
        self.edges = m.BLOCK[keep]
        self.tab = delta[keep]
        assert len(self.tab) == 141

    def __call__(self, orders):
        wins = (m.signs(orders) > 0).astype(np.uint8)
        code = np.zeros((len(wins), len(self.tab)), dtype=np.uint8)
        for e in self.edges.T:
            code *= 2
            code += wins[:, e]
        return self.tab[np.arange(len(self.tab)), code].sum(axis=1)


def unrank(indices):
    """Lexicographic permutations of 10 alternatives, zero based."""
    rank = np.array(indices, dtype=np.int64)
    answer = np.zeros((len(rank), 10), np.uint8)
    for i in range(10):
        rank, answer[:, 9-i] = divmod(rank, i + 1)
        rest = answer[:, 10-i:]
        rest += rest >= answer[:, 9-i:10-i]
    assert not rank.any()
    return answer


def all_scores(gain):
    """Counts over the entire finite domain, independent of the evaluation responses."""
    size = math.factorial(10)
    out = np.empty(size, dtype=np.int16)
    for i in range(0, size, 16384):
        rows = unrank(np.arange(i, min(i + 16384, size)))
        out[i:i+len(rows)] = gain(rows)
    return out


def cubes(orders, starts, gain):
    """Two groups of eight rankings for each base ranking and adjacent-swap pattern."""
    altered = np.broadcast_to(orders[:, None, :], (len(orders), 16, 10)).copy()
    for b in range(4):
        j, k = np.where(np.broadcast_to(BITS[None, :, b], (len(orders), 16)))
        i = starts[j, b]
        altered[j,k,i], altered[j,k,i+1] = altered[j,k,i+1], altered[j,k,i]
    return gain(altered.reshape(-1, 10)).reshape(-1, 16)


def witnesses(values, domain):
    loc = np.searchsorted(domain, values)
    assert np.array_equal(domain[loc], values)
    w = np.zeros((len(values), len(domain)), int)
    for j, c in enumerate(COEFF):
        w[np.arange(len(w)), loc[:,j]] += c
    assert np.all(w.sum(axis=1)==0) and np.all((w @ domain)==0)
    return w


def mod_rank(data):
    p = 1009
    a = np.array(data,dtype=np.int64) % p
    rank = 0
    for j in range(a.shape[1]):
        cand = np.flatnonzero(a[rank:,j])
        if not cand.size:
            continue
        k = int(rank + cand[0])
        a[[rank,k]] = a[[k,rank]]
        inv = pow(int(a[rank,j]), -1, p)
        a[rank] = (a[rank]*inv) % p
        a[rank+1:] = (a[rank+1:] - a[rank+1:,j,None]*a[rank]) % p
        rank += 1
    return rank


def exact(hist, price=F(1,10000)):
    """Exact rational replay exploiting the price and all stakes being rational."""
    q = price * m.NQ
    total = F()
    for b in (F(1,8), F(1,4), F(1,2), F(3,4), F(1)):
        total += math.prod((1 + b * (g-q)/(BOUND+q))**n for g,n in hist.items())
    return total / 5


def histogram(sample):
    u, n = np.unique(sample, return_counts=True)
    return dict(zip(map(int,u),map(int,n),strict=True))


def extremes(domain, total, squares, n, reflect=False):
    """Three support points attaining the lower integral for positive third derivative."""
    if reflect:
        return {-g:v for g,v in extremes(-domain[::-1],-total,squares,n).items()}
    lower = int(domain[0])
    centered = total - lower*n
    if centered == 0:
        assert squares == n*lower*lower
        return {lower:F(n)}
    ratio = F(squares-lower*total, centered)
    j = next(i for i,g in enumerate(domain) if int(g) >= ratio)
    assert j > 0
    if ratio == int(domain[j]):
        points = (lower, int(domain[j]))
        weights = (n - F(centered,points[1]-lower), F(centered,points[1]-lower))
    else:
        points = (lower, int(domain[j-1]), int(domain[j]))
        assert lower < points[1] < ratio < points[2]
        weights = tuple(
            F(squares-(x+y)*total+x*y*n,(z-x)*(z-y))
            for z,x,y in (points, points[1:]+points[:1], points[2:]+points[:2])
        )
    assert sum(weights)==n and min(weights)>=0
    assert sum(g*v for g,v in zip(points,weights,strict=True)) == total
    assert sum(g*g*v for g,v in zip(points,weights,strict=True)) == squares
    return {g:v for g,v in zip(points,weights,strict=True) if v>0}


def indicator(hist):
    q = .945
    return sum(math.exp(sum(float(n)*math.log1p(b*(g-q)/(BOUND+q))
                            for g,n in hist.items())) for b in s.BETS) / 5


def span_bound(domain, n):
    r = len(domain)-2
    a, b = divmod(n//8,r)
    lo = (a + 1)**(r-b) * (a + 2)**b
    hi = math.comb(n+r,r)
    return dict(lower_bits=(lo-1).bit_length(), upper_bits=(hi-1).bit_length())


def verify_basis(gain):
    scores = all_scores(gain)
    domain, first, counts = np.unique(scores, return_index=True, return_counts=True)
    domain = domain.astype(int)
    ids = np.repeat(first, len(PATTERNS))
    starts = np.tile(PATTERNS,(len(domain),1))
    values = cubes(unrank(ids), starts, gain)
    assert np.array_equal(values[:,0], scores[ids])
    basis = witnesses(values, domain)
    rank = mod_rank(basis)
    print("Support, limits, witness rank",len(domain),domain.min(),domain.max(),rank,flush=True)
    assert rank == len(domain)-2
    return domain, dict(support=len(domain), min=int(domain[0]), max=int(domain[-1]), rank=rank,
                        **span_bound(domain, 2000), domain=list(map(int,domain)),
                        order_frequencies=list(map(int,counts)))


def summarize(sample, domain):
    h = histogram(sample)
    assert set(h).issubset(set(map(int,domain)))
    y, q, n = int(sample.sum()), int(sample@sample), len(sample)
    val = exact(h)
    lo = indicator(extremes(domain,y,q,n))
    high = indicator(extremes(domain,y,q,n,True))
    assert lo <= float(val)*(1+1e-12) and high >= float(val)*(1-1e-12)
    return dict(n=n, total=y, squares=q, evidence=float(val), buy=bool(val>=20),
                lower=lo, upper=high)


if __name__ == "__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--private",type=Path,default=s.ROOT/"fitted")
    cli.add_argument("--out", type=Path)
    args=cli.parse_args()
    p,_=s.resume("gate",args.private,Path(__file__).parent)
    gain=Gain(p)
    d,r=verify_basis(gain)
    for role in "GE":
        x=s.cohort(role)
        z=s.hits(s.hit_table(p["projected"])-s.hit_table(p["me6"]),s.encode(x))
        r[role]=summarize(z,d)
        print(role,r[role])
    if args.out:
        args.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
