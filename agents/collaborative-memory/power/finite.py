"""Exact-size illustration for a menu of prices in a ternary paired comparison.

Every probability entering the certificate is an integer ratio.
The alternative probabilities are also exact, then rounded for display.
"""
import argparse
import csv
import math
from fractions import Fraction as F
from functools import cache
from pathlib import Path

N = 256
SQ = math.isqrt(N)
MIN = 32
MESSAGES = (1, 2, 4, 8, 16, 32, N - MIN + 1)
FEES = (0, 1, 4, 12)
W = 4096
SCALE = 20 * SQ
DEN = W * SCALE
ALPHA = F(1, 20)
SPLITS = 4
assert SQ * SQ == N
assert len(MESSAGES) == len(set(MESSAGES))


def grid(m):
    if m == N - MIN + 1:
        return tuple(range(MIN,N+1))
    if m == 1:
        return (N,)
    # Rounded geometric spacing. The saved grid is verified by integer comparisons.
    g = tuple(round(MIN * (N/MIN)**(i/(m-1))) for i in range(m))
    for i,x in enumerate(g):
        v = (2*MIN)**(m-1-i) * (2*N)**i
        assert (2*x-1)**(m-1) <= v <= (2*x+1)**(m-1)
    assert tuple(sorted(set(g))) == g
    return g


GRIDS = tuple(grid(m) for m in MESSAGES)


@cache
def code(r):
    choices = []
    for g in GRIDS:
        upper = next(x for x in g if x >= r)
        lower = max((x for x in g if x <= r), default=upper)
        if lower == upper:
            mix = 0
        else:
            mix = round(F((r-lower)*W, upper-lower))
        choices.append((lower,upper,mix))
    return choices


@cache
def buy_prob(r, surplus):
    """Public integer surplus S-j and two possible encoded levels."""
    def accept(d):
        return max(0,min(SCALE,SCALE*surplus + SCALE//2 - 33*d))
    return tuple((W-mix)*accept(low) + mix*accept(high) for low,high,mix in code(r))


@cache
def vector(h,s,j):
    assert 0 <= h <= N and -h<=s<=h and (h-s)%2==0
    if s <= j:
        return (0,)*len(GRIDS)
    if s >= j+28:
        return (DEN,)*len(GRIDS)
    r = max(MIN,1+math.isqrt(max(0,N*h-s*s-1)))
    return buy_prob(r,s-j)


def check():
    for j in FEES:
        for h in range(N+1):
            prev=(0,)*len(GRIDS)
            for s in range(-h,h+1,2):
                v=vector(h,s,j)
                assert all(x<=y<=DEN for x,y in zip(prev,v,strict=True))
                prev=v
    for h in range(N+1):
        for s in range(-h,h+1,2):
            rows=[vector(h,s,j) for j in FEES]
            assert all(all(y<=x for x,y in zip(a,b,strict=True)) for a,b in zip(rows,rows[1:]))


def binom_weights(n,x,y):
    """Unnormalized probabilities for Bin(n,x/(x+y))."""
    if x==0:
        return [y**n]+[0]*n
    if y==0:
        return [0]*n+[x**n]
    z = [y**n]
    for k in range(n):
        v,r=divmod(z[-1]*(n-k)*x, (k+1)*y)
        assert r==0
        z.append(v)
    assert sum(z)==(x+y)**n
    return z


def add(acc, mass, h, s, j):
    for idx,f in enumerate(vector(h,s,j)):
        acc[idx]+=mass*f


def coefficients(j):
    """Supremum over all null probabilities reduces to two Bernstein curves."""
    factor=(2*N)**N*DEN
    low,high=[],[]
    for t in range(N+1):
        # q <= j/N, maximal mean q. Mix zero with the plus/zero endpoint.
        a=[0]*len(GRIDS)
        for h,wt in enumerate(binom_weights(t,2*j,2*N-2*j)):
            if wt:
                add(a,wt,h,h,j)
        low.append([v*(2*N)**(N-t) for v in a])
        # q >= j/N, maximal mean j/N. t two-sided trials and N-t plus/zero trials.
        a=[0]*len(GRIDS)
        b=binom_weights(t,N+j,N-j)
        suffix=b.copy()+[0]
        for v in range(t-1,-1,-1):
            suffix[v]+=suffix[v+1]
        for u,wt in enumerate(binom_weights(N-t,2*j,2*N-2*j)):
            if not wt:
                continue
            # For s=u+2v-t, scores <= j never buy and >= j+28 always buy.
            first=max(0,(j-u+t)//2+1)
            final=min(t+1,max(0,(j+28-u+t+1)//2))
            for v in range(first,final):
                add(a,wt*b[v],u+t,u+2*v-t,j)
            if final<=t:
                add(a,wt*suffix[final],u+t,u+2*final-t,j)
        high.append(a)
    assert low[-1]==high[0]
    return factor,low,high


def split_max(coef, depth):
    """Bisect integer Bernstein coefficients. Scale all results by 2**(n*depth)."""
    if depth==0:
        return max(coef)
    n=len(coef)-1
    if coef[0]==max(coef) or coef[-1]==max(coef):
        return max(coef)<<(n*depth)
    left,right=[],[]
    for k in range(n+1):
        left.append(coef[0]<<(n-k))
        right.append(coef[-1]<<(n-k))
        coef=[x+y for x,y in zip(coef,coef[1:])]
    return max(split_max(left,depth-1),split_max(right[::-1],depth-1))


def bounds(j):
    den,low,high=coefficients(j)
    return [F(max(split_max([r[i] for r in table],SPLITS) for table in (low,high)),
              den<<(N*SPLITS)) for i in range(len(GRIDS))]


def fixed(j,q,mu):
    """Direct trinomial sum. q/N is change probability. mu/N is mean gain."""
    assert 0 <= mu <= q <= N
    acc=[0]*len(GRIDS)
    for h,v in enumerate(binom_weights(N,2*q,2*(N-q))):
        if v==0:
            continue
        for k,weight in enumerate(binom_weights(h,q+mu,q-mu)):
            mass,rem=divmod(v*weight,(2*q)**h)
            assert rem==0
            add(acc,mass,h,2*k-h,j)
    return [F(x,DEN*(2*N)**N) for x in acc]


def main():
    check()
    lim={j:bounds(j) for j in FEES}
    retain=[min(1,ALPHA/max(lim[j][i] for j in FEES)) for i in range(len(GRIDS))]
    for j in FEES:
        for q in (0,1,4,9,16,32,64,96,128,192,255,256):
            val=fixed(j,q,min(q,j))
            assert all(a<=b for a,b in zip(val,lim[j],strict=True))
    rows=[]
    for j in FEES:
        for q in (16,64,144,256):
            mu=j+2*math.isqrt(q)
            if mu>q:
                continue
            vals=fixed(j,q,mu)
            for i,m in enumerate(MESSAGES):
                size=lim[j][i]*retain[i]
                assert size<=ALPHA
                rows.append(dict(n=N,j=j,q=q,mu=mu,m=m,retain=float(retain[i]),
                                 raw_bound=float(lim[j][i]),size_bound=float(size),
                                 power=float(vals[i]*retain[i]),
                                 h=(mu-j)/math.sqrt(q-mu*mu/N)))
    print("Certified all ternary nulls at four possible prices.")
    print("Worst size bounds",[(m,float(max(lim[j][i] for j in FEES)),float(retain[i]))
                               for i,m in enumerate(MESSAGES)])
    print("Mean across displayed alternatives",
          [round(sum(r["power"] for r in rows if r["m"]==m)*len(MESSAGES)/len(rows),6)
           for m in MESSAGES])
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    rows=main()
    if args.out:
        with args.out.open("w") as out:
            writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:format(v,".11g") for k,v in row.items()})
