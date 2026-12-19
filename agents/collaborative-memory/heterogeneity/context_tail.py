"""Use retained sign/pair counts and two tail counts to decide in four contexts.

For fixed B,n and a fixed hurdle b, test T>b and T<−b. The six low means
and two directional events share the error budget. No raw user rows.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import product
from operator import index
from pathlib import Path
import argparse
import json

from tail import cdf_bounds, certified, common_threshold, cutoff, interaction_interval, lower, trial

SIGNS=tuple(product((-1,1),repeat=2))


@dataclass(frozen=True)
class Archive:
    n:int
    B:int
    k:int
    totals:tuple
    below:int
    above:int


def retain(reports,n,B,k=None):
    """Reports in order X,Y,Z,YZ,XZ,XY. Check full three-sign feasibility."""
    n,B=index(n),index(B)
    if min(n,B)<1:
        raise ValueError("need positive group and market counts")
    k=common_threshold(n,B) if k is None else index(k)
    if not 1<=k<=n:
        raise ValueError("threshold outside 1,...,n")
    sums=[0]*6
    minus=plus=seen=0
    for row in reports:
        r=tuple(map(index,row))
        if len(r)!=6 or any(abs(x)>n or (x-n)%2 for x in r):
            raise ValueError("expected six sign totals of n rows")
        singles=[(n+x)//2 for x in r[:3]]
        double=[n+r[i]+r[j]+r[c] for i,j,c in ((0,1,5),(0,2,4),(1,2,3))]
        if any(t%4 for t in double):
            raise ValueError("pair counts must be integral")
        xy,xz,yz=(t//4 for t in double)
        x,y,z=singles
        if max(0,xy+xz-x,xy+yz-y,xz+yz-z)>min(xy,xz,yz,n-x-y-z+xy+xz+yz):
            raise ValueError("no compatible three-sign file")
        for i,x in enumerate(r):
            sums[i]+=x
        minus+=abs(r[0]-r[3])>=2*k
        plus+=abs(r[0]+r[3])>=2*k
        seen+=1
    if seen!=B:
        raise ValueError("wrong number of markets")
    return Archive(n,B,k,tuple(sums),minus,plus)


def exp_upper(a):
    """Rational upper bound on exp(-a), a>=0."""
    assert a>=0
    total=term=F(1)
    for i in range(1,41):
        term*=F(a)/i
        total+=term
    return 1/total


@cache
def radius(B,alpha):
    lo,hi=0,2000
    while hi-lo>1:
        step=(lo+hi)//2
        if 12*exp_upper(B*F(step,1000)**2/2)<=alpha/2:
            hi=step
        else:
            lo=step
    # Even for an arbitrarily small level, range alone gives radius two.
    return F(hi,1000)


def intervals(a,b=F(1,4),alpha=F(1,20),bits=16):
    """Simultaneous gain intervals for rule xy over −xy, and context mass bounds."""
    b,alpha=None if b is None else F(b),F(alpha)
    if (b is not None and not 0<=b<1) or not 0<alpha<1:
        raise ValueError("invalid hurdle or error budget")
    if b is None:
        left,right=interaction_interval(a.below,a.above,a.B,a.n,a.k,alpha/2,bits)
        if (left,right)==(-1,1):
            return {key: (F(0), F(1), F(-1), F(1)) for key in SIGNS}
    else:
        floor=lower(a.n,a.k,(1-b)/2)
        pos=certified(a.B,floor,a.below,alpha/4)
        neg=certified(a.B,floor,a.above,alpha/4)
        if pos and neg:
            return {key: (F(0), F(1), F(-1), F(1)) for key in SIGNS}
        left,right=(-1,1) if pos==neg else ((b,1) if pos else (-1,-b))
    mx,my,mz,myz,mxz,mxy=(F(x,a.n*a.B) for x in a.totals)
    w=3*radius(a.B,alpha)
    out={}
    for x,y in SIGNS:
        den=1+x*mx+y*my+x*y*mxy
        ml=max(F(0),den-w)
        mr=min(F(4),den+w)
        top=x*y*mz+x*myz+y*mxz
        lo,hi=F(-1),F(1)
        if ml>0:
            vals=[numer/q for numer in (top+left-w,top+right+w) for q in (ml,mr)]
            lo,hi=max(F(-1),min(vals)),min(F(1),max(vals))
            if lo>hi:
                lo,hi=F(-1),F(1)
        out[x,y]=(ml/4,mr/4,lo,hi)
    return out


def recommend(bounds,price=F(0)):
    """Price measured in hits per request. Return direction of incremental gain."""
    return {key:("switch" if lo>price else "stay" if hi<price else "unresolved")
            for key,(_,_,lo,hi) in bounds.items()}


def example():
    n,B,k,d=811,4096,46,F(1,30)
    b=F(1,4)
    alpha=F(1,20)
    theta=d*d*(n-1)
    assert theta==F(9,10) and k==common_threshold(n,B)
    p0=lower(n,k,(1-b)/2)
    cut=cutoff(B,p0,alpha/4)
    assert cut==20
    assert cdf_bounds(B,p0,cut)[1]<alpha/4<cdf_bounds(B,p0,cut+1)[0]
    good=trial(n,k,(1-theta)/2,d)
    bad=trial(n,k,(1+theta)/2,F(0))
    win=cdf_bounds(B,good,cut)[0]
    conflict=cdf_bounds(B,bad,cut)[1]
    w=radius(B,alpha)
    e=F(3,1000)
    miss=12*exp_upper(B*e**2/(2*(d*d+F(1,n))))
    guaranteed=(b-3*(w+e))/(1+3*(w+e))
    assert w==F(55,1000) and guaranteed>F(1,20)
    assert win-conflict-miss>F("0.9943")
    out=dict(n=n,B=B,k=k,price="1/20",hurdle=str(b),alpha=str(alpha),radius=str(w),
             individual_low_radius_error=float(12*exp_upper(B*w*w/2)),
             threshold=cut,tail_null_lower=float(p0),
             false_certificate_per_direction=float(cdf_bounds(B,p0,cut)[1]),
             correct_event_lower=float(win),conflict_upper=float(conflict),
             means_bad_upper=float(miss),guaranteed_margin=str(guaranteed),
             correct_all_lower=float(win-conflict-miss),
             pooled_bits=6*(n*B).bit_length(),extra_bits=2*B.bit_length(),
             direct_bits=7*(n*B).bit_length())
    return out


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    result=example()
    print(result)
    if args.out:
        args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
