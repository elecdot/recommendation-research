"""Check the implemented weighted rank rule and the finite certificates."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod

from archive import (Design, certificate, ceil_sqrt, evaluate,
                     expected_coefficients, inspect, rank_estimator, times)
from check_rank_review import jet_columns, rank_squared


def direct_moments(spec, poly, change):
    p=[p+sum(x*v[j] for x,v in zip(change,spec.changes,strict=True))
       for j,p in enumerate(spec.base)]
    if min(p)<0:
        return None
    counts={(0,)*len(spec.phi[0]):Q(1)}
    for _ in range(spec.n):
        new=defaultdict(Q)
        for u,mass in counts.items():
            for row,x in zip(spec.phi,p,strict=True):
                new[tuple(a+b for a,b in zip(u,row,strict=True))]+=mass*x
        counts=dict(new)
    val=sum(mass*evaluate(poly,u) for u,mass in counts.items())
    moment=sum(mass*evaluate(poly,u)**2 for u,mass in counts.items())
    return val,moment,spec.expect(p)


def check_moments():
    cases=0
    ranks=0
    profiles=[(0,),(1,),(2,),(3,)]
    basis=[(-1,1,0,0),(1,-2,1,0),(-1,3,-3,1)]
    for phi in [profiles,[(i-1,4-2*i) for i in range(4)],
                [(0,0),(1,0),(0,1),(1,1)],[(2,),(2,),(3,),(4,)]]:
        for k in [2,3,4]:
            # Uniform reference. The independent code uses z-1, this code log z.
            columns=jet_columns(phi,basis,k)
            for h,b in product(((Q(1,8),Q(1,32),0),(0,0,Q(1,15)),
                                (Q(1,7),0,Q(1,15)),(0,0,0)),(3,397)):
                d=Design.read(dict(features=phi,payoff=[1,3,-1,2],reference=["1/4"]*4,
                                   directions=basis,widths=h,markets=b,n=5,order=k))
                poly,r2=rank_estimator(d)
                slopes=[d.expect(v) for v in d.changes]
                assert rank_squared(columns,slopes,h,d.n,b)==r2
                ranks+=1
                bias,v=certificate(d,poly)
                mean=expected_coefficients(d,poly)
                sq=expected_coefficients(d,times(poly,poly,2*k))
                r0=d.expect(d.base)
                for x in product(*[sorted({-w,Q(0),w}) for w in h]):
                    vals=direct_moments(d,poly,x)
                    if vals is None:
                        continue
                    m1,m2,t=vals
                    assert evaluate(mean,x)==m1 and evaluate(sq,x)==m2
                    assert abs(m1-t)<=bias
                    assert m2-2*r0*m1+r0*r0<=v
                    cases+=1
    print("Rank designs and direct moment checks:",ranks,cases)


def challenge():
    spec=Design.read(dict(features=[[0],[1],[2],[3]],payoff=[0,0,0,1],
                          reference=["1/4"]*4,directions=[[-1,3,-3,1]],
                          widths=["1/12"],n=16,markets=16**4,order=3))
    poly,r2=rank_estimator(spec)
    assert r2==Q(16,spec.markets)
    assert certificate(spec,poly)[0]==0
    for x in [Q(j,60) for j in range(-5,6)]:
        m,_,t=direct_moments(spec,poly,(x,))
        assert m==t
    for i in range(101):
        v=Q(i,89)
        assert ceil_sqrt(v)**2>=v
        assert ceil_sqrt(v)-Q(1,10**12)<=0 or (ceil_sqrt(v)-Q(1,10**12))**2<v
    for bad in ([],[{"sums":[0],"count":0}],[{"sums":[49],"count":spec.markets}]):
        try:
            inspect(spec,bad,0)
        except ValueError:
            pass
        else:
            raise AssertionError("bad aggregate accepted")
    tiny=Design.read(dict(features=[[-1],[1]],payoff=[0,0],reference=["1/2","1/2"],
                          directions=[],widths=[],n=2,markets=1,order=2))
    for p in ({(3,):1},{(-1,):1},{(0,0):1}):
        try:
            certificate(tiny,p)
        except ValueError:
            pass
        else:
            raise AssertionError("out-of-contract polynomial accepted")
    assert certificate(tiny,{(2,):1})==(Q(2),Q(8))
    print("Cubic, rounding and malformed inputs passed")


def pivot():
    # Exact conditional moments on three other signs with known/fixed conditional means.
    # Mix two laws with different high-order dependence but common means.
    laws=[]
    for t in (-1,1):
        atoms=list(product((-1,1),repeat=4))
        p=[Q(8+t*prod(x)+3*x[0]*x[1]+2*t*x[2]*x[3],128) for x in atoms]
        assert min(p)>0 and sum(p)==1
        laws.append(p)
    mean=[sum(mass*prod(row) for mass,row in zip(p,atoms)) for p in laws]
    # Products over four factors see rows with either one group or two pairs.
    for p,t in zip(laws,mean):
        moments={}
        for j in (1,2,5):
            sums={(0,0,0,0):Q(1)}
            for _ in range(j):
                new=defaultdict(Q)
                for x,mass in sums.items():
                    for row,prob in zip(atoms,p):
                        y=tuple(a+b for a,b in zip(x,row))
                        new[y]+=mass*prob
                sums=dict(new)
            moments[j]=sum(w*prod(x) for x,w in sums.items())/j
        assert moments[1]==t==(4*moments[2]-moments[5])/3
    print("Extrapolation in pivot count: two conditional laws, orders one through four")


def seven():
    # Two types of degree-4/5 graphs. For a row split, the color boundaries
    # must be complementary four-sets, so the red degree boundary has size four.
    match=((0,1),(2,3),(4,5),(6,7))
    star=((0,1),(0,2),(0,3),(4,5),(6,7))
    def red(graph):
        count=0
        for chosen in product((0,1),repeat=len(graph)):
            boundary=set()
            for pair,keep in zip(graph,chosen):
                if keep:
                    boundary.symmetric_difference_update(pair)
            count+=len(boundary)==4
        return count
    assert (red(match),red(star))==(6,14)
    print("Four-four splits on matching and star:",red(match),red(star))


if __name__=="__main__":
    check_moments()
    challenge()
    pivot()
    seven()
