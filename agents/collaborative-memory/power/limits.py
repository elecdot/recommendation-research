"""Rational certificates for net-total-only decisions and a shorter monotone code."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from finite import N, FEES, DEN, ALPHA, binom_weights, bounds, vector


BASE=(2*N)**N
SCENARIOS=tuple((j,q,j+2*int(q**.5)) for j in FEES for q in (16,64,144,256)
                if j+2*int(q**.5)<=q)
RES=10**9


def marginal(q,mu):
    """Distribution of S+N by the derivative identity for a quadratic raised to N."""
    a,b,c=q-mu,2*N-2*q,q+mu
    if not a:
        return [0]*N+binom_weights(N,c,b)
    p=[a**N]
    for k in range(2*N):
        nxt,rem=divmod(b*(N-k)*p[-1]+(c*(2*N+1-k)*p[-2] if k else 0), a*(k+1))
        assert not rem and nxt>=0
        p.append(nxt)
    assert sum(p)==BASE
    return p


def joint(q,mu):
    for h,v in enumerate(binom_weights(N,2*q,2*(N-q))):
        if not v:
            continue
        for k,u in enumerate(binom_weights(h,q+mu,q-mu)):
            wt,rem=divmod(v*u,(2*q)**h)
            assert not rem
            yield h,2*k-h,wt


def dual(j):
    weights=[marginal(q,mu) for price,q,mu in SCENARIOS if price==j]
    obj=list(map(sum,zip(*weights,strict=True)))
    null=[marginal(q,j) for q in range(j,N+1)]
    # Any nonnegative dual weights prove a bound. LP is just a search device.
    sol=linprog(-np.array([x/BASE for x in obj]),
                A_ub=[[x/BASE for x in row] for row in null],
                b_ub=np.full(len(null),float(ALPHA)),bounds=(0,1))
    assert sol.success
    chosen={j+k:max(0,round(float(-v)*RES)) for k,v in enumerate(sol.ineqlin.marginals)
            if -v>=.5/RES}
    coeff=[mass*RES for mass in obj]
    for q,u in chosen.items():
        assert u>=0
        coeff=[v-u*w for v,w in zip(coeff,null[q-j],strict=True)]
    high=ALPHA*sum(chosen.values())/RES + F(sum(max(0,w) for w in coeff),RES*BASE)
    return chosen,high


def prefix():
    """Choose a downward rounding of what would have been a full-code decision."""
    k=len(FEES)
    # Benefit of answering a lower fee i by the calibrated decision at fee j >= i.
    utility={}
    for price,q,mu in SCENARIOS:
        i=FEES.index(price)
        check=[0]*(2*N+1)
        for h,s,weight in joint(q,mu):
            check[s+N]+=weight
            if s<=0 or not weight:
                continue
            row=utility.setdefault(s,[[0]*(k+1) for _ in range(k)])
            for j in range(i,k):
                row[i][j]+=weight*vector(h,s,FEES[j])[-1]
        assert check==marginal(q,mu)
    keep=min(1,ALPHA/max(bounds(j)[-1] for j in FEES))
    for m in range(1,k+2):
        total=0
        plan={}
        for s,row in utility.items():
            best=-1
            for ends in combinations(range(k),m-1):
                selected=tuple(next((j for j in ends if j>=i),k) for i in range(k))
                score=sum(row[i][selected[i]] for i in range(k))
                if score>best:
                    best=score
                    plan[s]=selected
            total+=best
        expectation=keep*F(total,len(SCENARIOS)*BASE*DEN)
        results=[]
        for price,q,mu in SCENARIOS:
            i=FEES.index(price)
            numerator=0
            for h,s,weight in joint(q,mu):
                if s<=0:
                    continue
                j=plan[s][i]
                if j<k:
                    assert j>=i
                    numerator+=weight*vector(h,s,FEES[j])[-1]
            results.append(dict(m=m,j=price,q=q,mu=mu,power=keep*F(numerator,BASE*DEN)))
        assert sum(r["power"] for r in results)/len(results)==expectation
        print("messages",m,"mean",float(expectation),flush=True)
        yield results


def main():
    upper=F()
    for j in FEES:
        multipliers,part=dual(j)
        print("null multipliers / 1e9",j,multipliers,"part",float(part),flush=True)
        upper+=part/len(SCENARIOS)
    print("net count only upper",float(upper),flush=True)
    groups=list(prefix())
    first=sum(r["power"] for r in groups[1])/len(SCENARIOS)
    print("one extra bit versus upper",float(first-upper),flush=True)
    return [dict(r,power=float(r["power"]),net_only_bound=float(upper)) for group in groups for r in group]


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    rows=main()
    if args.out:
        with args.out.open("w") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k:format(v,".12g") for k,v in row.items()})
