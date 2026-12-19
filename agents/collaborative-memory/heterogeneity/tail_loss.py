"""Exact moment and Gaussian overlap certificates for opposite signs at one summary."""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement,product
from math import prod,sqrt,lcm
from pathlib import Path
import csv

from tail import SETTINGS

CUBE=tuple(product((-1,1),repeat=3))
LABELS=(1,2,4,6,5,3)
POLY=tuple((k,) for k in LABELS)+tuple(combinations_with_replacement(LABELS,2))
SIGNS=tuple((-1)**(k in (1,2,4)) for k in LABELS)


def walsh(x,k):
    return prod(t for i,t in enumerate(x) if k&(1<<i))


def sources(n,d,side):
    t=side*(n-1)*d*d
    out=[]
    for z in CUBE:
        if prod(z)!=-side:
            continue
        row={}
        for x in CUBE:
            r=1+t*prod(x)+d*sum(w*(v-side*walsh(x,k)) for w,v,k in zip(z,x,LABELS[3:]))
            row[x]=r/8
        assert all(v>0 for v in row.values()) and sum(row.values())==1
        m=tuple(sum(w*walsh(x,k) for x,w in row.items()) for k in range(8))
        assert m[0]==1 and m[7]==t
        assert tuple(m[k] for k in LABELS)==tuple(d*v for v in z+tuple(-side*j for j in z))
        out.append(m)
    assert len(out)==4
    return tuple(out)


def minor_det(M):
    """Fraction-free, positive definite matrices only."""
    n=len(M)
    den=lcm(*(x.denominator for row in M for x in row))
    a=[[int(x*den) for x in row] for row in M]
    old=1
    for k in range(n-1):
        t=a[k][k]
        assert t>0
        for i in range(k+1,n):
            for j in range(k+1,n):
                a[i][j],r=divmod(t*a[i][j]-a[i][k]*a[k][j],old)
                assert not r
        old=t
    assert a[-1][-1]>0
    return F(a[-1][-1],den**n)


@cache
def partitions(labels):
    if not labels:
        return ((),)
    head,*tail=labels
    out=[]
    for entry in partitions(tuple(tail)):
        out.append((head,)+entry)
        for j,v in enumerate(entry):
            out.append(entry[:j]+(v^head,)+entry[j+1:])
    return tuple(out)


def summary(n,d,side):
    laws=sources(n,d,side)

    @cache
    def moment(keys):
        val=F()
        for groups in partitions(keys):
            c=prod(n-j for j in range(len(groups)))
            val+=c*sum(prod(m[i] for i in groups) for m in laws)/4
        return val

    mean=tuple(map(moment,POLY))
    assert all(t==0 for t in mean[:6])
    for term,mu in zip(POLY[6:],mean[6:]):
        assert mu==(n*(1+(n-1)*d*d) if term[0]==term[1] else 0)
    cov=[[moment(tuple(sorted(x+y)))-u*v for x,u in zip(POLY,mean)]
         for y,v in zip(POLY,mean)]
    return mean,cov


def certificate(n,d):
    a,X=summary(n,d,1)
    b,Y=summary(n,d,-1)
    assert a==b
    flip=[(-1)**sum(i in (1,2,4) for i in y) for y in POLY]
    assert all(p==flip[i]*flip[j]*q for i,(x,y) in enumerate(zip(X,Y))
               for j,(p,q) in enumerate(zip(x,y)))
    midpoint=[[(u+v)/2 for u,v in zip(x,y)] for x,y in zip(X,Y)]
    ratio=minor_det(X)/minor_det(midpoint)
    assert 0<ratio<=1 and minor_det(X)==minor_det(Y)
    error=(1-sqrt(1-float(ratio)))/2
    floor=int(10**8*error)
    lower=F(floor,10**8)
    assert 4*lower*(1-lower) <= ratio
    return dict(n=n,d=str(d),theta=str((n-1)*d*d),
                dimension=len(X),affinity_squared=str(ratio),
                gaussian_error_lower=f"{float(lower):.8f}")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    records=[certificate(n,d) for n,d,_ in SETTINGS]
    print([(r["n"],float(F(r["affinity_squared"])),r["gaussian_error_lower"]) for r in records])
    if args.out:
        with args.out.open("w") as f:
            writer=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
