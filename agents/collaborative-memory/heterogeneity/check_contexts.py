"""Synthetic regression checks of public-interval decisions. No external rows."""
from fractions import Fraction as F
from itertools import product
from math import comb
from random import Random

import numpy as np

import context_tail as ct
import tail
import tail_development as dev


def development():
    rng=np.random.default_rng(19802)
    X=2*rng.integers(0,2,(512,10))-1
    sums=dev.low(X,2)
    left,right=dev.feasible(sums/2)
    assert np.array_equal(left,right)
    assert np.array_equal(left.mean(axis=0),dev.high(X))
    t,m,joint=dev.mass(X)
    for i,(a,b,c) in enumerate(dev.TRIPLE):
        for k,(u,v) in enumerate(dev.CTX):
            keep=(X[:,a]==u)&(X[:,b]==v)
            assert keep.mean()==m[i,k]
            assert X[keep,c].sum()/len(X)==joint[i,k]
    totals=dev.low(X,len(X))[0]/len(X)
    _,gram=dev.controls(X)
    for n in dev.SIZES:
        tag=dev.homogeneous(X,n,gram,totals)
        centered=X-X.mean(axis=0)
        group=centered.reshape(-1,n,10).sum(axis=1)
        cp=group[:,dev.TRIPLE].prod(axis=2).mean(axis=0)
        first,pairs=totals[:,:3],totals[:,3:]
        beta=(len(X)-n)*(len(X)-2*n)/((len(X)-1)*(len(X)-2))
        raw=cp/n/beta+(first*pairs).sum(axis=1)-2*first.prod(axis=1)
        assert np.max(abs(raw-tag))<1e-11
        for inv in dev.intervals(dev.low(X,n),n,"family").values():
            L,U,w,_,_=inv
            assert np.all(L<=U)
            a,b=dev.use_interval(totals,L,U,w)
            assert a.shape==(120,) and b.shape==(120,4)

    # Mutually excluding one-sided inferences must suppress even an otherwise
    # decisive low-order numerator. Both tail counts are zero here.
    clash=np.ones((16384,10),int)
    clash[1::2,1]=-1
    q=dev.low(clash,2)
    L,U,w,_,conflicts=dev.intervals(q,2,"family")["elevated"]
    a,b=dev.use_interval(q.mean(axis=0)/2,L,U,w)
    assert conflicts>0 and w[0]==2 and not a[0] and not b[0].any()
    print("Clash fallback checked",conflicts,"of 120")


def probabilities():
    for n in range(1,34):
        for k in range(1,n+1):
            from_scratch=[]
            for i in range(n+1):
                z=tail.tails(i,k)
                while len(from_scratch)>1:
                    u,a=from_scratch[-2]
                    v,b=from_scratch[-1]
                    if (z-b)/(i-v)>(b-a)/(v-u):
                        break
                    from_scratch.pop()
                from_scratch.append((i,z))
            assert tuple(from_scratch)==tail.hull(n,k)
    for B in range(1,9):
        for p in [F(j,8) for j in range(9)]:
            for k in range(-1,B+1):
                prob=sum((comb(B,i)*p**i*(1-p)**(B-i) for i in range(k+1)),F())
                assert prob==tail.binomial_cdf(B,p,k)
                assert tail.certified(B,p,k,F(1,40))==(prob<=F(1,40))
                if 0<prob<1:
                    assert tail.certified(B,p,k,prob)
                    assert not tail.certified(B,p,k,prob*(1-F(1,2**103)))
    rng=Random(37681)
    for _ in range(250):
        B=rng.randrange(17,351)
        p=F(rng.randrange(1,101),101)
        k=int(B*p)+rng.randint(-7,7)
        v=F(rng.randrange(1,201),201)
        assert tail.certified(B,p,k,v)==(tail.binomial_cdf(B,p,k)<=v)
    # Tail confidence set inversion must contain every price point satisfying
    # both exact inequalities, and respect the actual one-sided cutoffs.
    B=16
    level=F(1,20)
    for a,b in ((1,2),(0,13),(14,14),(0,0),(13,0)):
        lo,hi=tail.interaction_interval(a,b,B,8,2,level,12)
        for price in (F(x,32) for x in range(-32,33)):
            minus=tail.binomial_cdf(B,tail.lower(8,2,(1-price)/2),a)<=level/2
            plus=tail.binomial_cdf(B,tail.lower(8,2,(1+price)/2),b)<=level/2
            if not minus and not plus:
                assert lo<=price<=hi
            assert tail.classify(a,b,B,8,2,level,price)==int(minus)-int(plus)
    assert all(1<=tail.common_threshold(n,B)<=n for n in range(1,100))
    print("Exact decisions and dyadic enclosure checked")


def contexts():
    for record in ((1,1,1,1,1,-1), (2,2,2,0,2,2), (0,0,0,1,1)):
        try:
            ct.retain([record],2,1)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid report accepted")
    for n in (1,2,3,4):
        # Every feasible empirical table on n cube rows should pass.
        from itertools import combinations_with_replacement
        base=[(x,y,z,y*z,x*z,x*y) for x,y,z in product((-1,1),repeat=3)]
        for sample in combinations_with_replacement(base,n):
            report=tuple(map(sum,zip(*sample)))
            assert ct.retain([report],n,1).totals==report
    profiles=tuple(product((-1,1),repeat=3))
    for sign in (-1,1):
        rows=[(x,y,z,y*z,x*z,x*y) for x,y,z in profiles if x*y*z==sign]
        # Deterministic single-pattern markets are legal, including odd n.
        reports=[tuple(v*811 for v in x) for x in rows]
        a=ct.retain(iter(reports*1024),811,4096)
        assert a.k==46 and set(a.totals)=={0}
        assert (a.below,a.above)==((0,4096) if sign==1 else (4096,0))
        ci=ct.intervals(a)
        verdict=ct.recommend(ci,F(1,20))
        assert all(z==("switch" if sign==1 else "stay") for z in verdict.values())
        for l,r,u,v in ci.values():
            assert l<=F(1,4)<=r and u<=sign<=v
    conflict=ct.Archive(811,4096,46,(0,)*6,0,0)
    assert set(ct.recommend(ct.intervals(conflict)).values())=={"unresolved"}
    # Each market consists of 10,9,3,3 of the four X,Y patterns,
    # all with positive Z. Low means alone could settle a sign, but
    # the two tests disagree and the conservative rule suppresses it.
    biased=ct.retain([(13,1,25,1,13,1)]*4096,25,4096,k=8)
    assert biased.above==biased.below==0
    assert set(ct.recommend(ct.intervals(biased)).values())=={"unresolved"}
    # n odd. To stress every corner outside the test parities, use a symmetric
    # enclosing box on the six means. The exact formula should imply the bound.
    e=F(3,1000)
    assert ct.radius(4096,F(1,10**350))==F(2)
    h=ct.radius(4096,F(1,20))
    for b in (-1,1):
        for x,y in ct.SIGNS:
            for z in product((e,-e),repeat=6):
                d=1+x*z[0]+y*z[1]+x*y*z[5]
                off=x*y*z[2]+x*z[3]+y*z[4]
                lower=(F(1,4)+b*off-3*h)/(d+3*h)
                assert lower>=F(38,587)
    print("Two signed archives, possible conflict, and conditional margin checked")


if __name__=="__main__":
    development()
    probabilities()
    contexts()
