"""Finite checks of the post-protocol combined decision rule."""
from itertools import combinations_with_replacement, product
from math import exp

import numpy as np
from scipy.stats import binom

from frontier import plan, validate
from policy import F, PHI, CELLS
from simulate import score


def masks():
    for n in range(1,5):
        feasible={tuple(PHI[list(v)].sum(axis=0)) for v in combinations_with_replacement(range(8),n)}
        for row in product(range(-n,n+1,2),repeat=6):
            a=np.array([row,row])
            try:
                validate(a,n)
            except ValueError:
                assert row not in feasible
            else:
                assert row in feasible
    print("Every feasible and infeasible sign table through four rows checked.")


def exact_ternary():
    checks=0
    for n in range(1,8):
        c=3-2/n
        for neg in range(7):
            for pos in range(7-neg):
                law=np.array([neg,6-neg-pos,pos])/6
                summed=np.polynomial.polynomial.polypow(law,n)
                s=np.arange(len(summed))-n
                for b in np.arange(-3,4)/3:
                    w=((s-(n-1)*b)**2+(n-1)*b*b)/n
                    for rate in (1e-3,.03,.15,.4,1.,5.):
                        mgf=summed@np.exp(-rate*w)
                        assert mgf<=1-(1-exp(-rate*c))*(pos+neg)/(6*c)+1e-12
                        checks+=1
    print(f"Stronger centered bound checked at {checks} settings.")


def gains(law,c):
    ans=np.zeros(4)
    den=np.zeros(4)
    for (x,y,z),p in zip(product((-1,1),repeat=3),law,strict=True):
        i=CELLS.index((x,y))
        ans[i]+=4*p*(x*y*z-c)
        den[i]+=4*p
    return ans,den


def purchasing():
    rng=np.random.default_rng(324510)
    calls=0
    no_calls=0
    conditions=0
    tests=0
    bought=0
    for it in range(240):
        p=rng.dirichlet(np.full(8,.75),size=4)
        n=(2,7,16,32)[it%4]
        b=(32,256,1024)[it%3]
        m=(15,70,213)[it%3]
        price=float(rng.choice([0.,.1,.27,1.]))
        tables=rng.multinomial(n,p[rng.integers(4,size=b)])@PHI
        a=plan(tables,n,price,m,bet=bool(it%2))
        law=p.mean(axis=0)
        g,d=gains(law,price)
        theta=law@F
        covered=np.all((a.lower<=g+1e-11)&(g<=a.upper+1e-11))
        check=covered and a.theta[0]<=theta<=a.theta[1] and np.all(
            abs(a.base-(g-theta))<=a.radius+1e-10)
        if check:
            conditions+=1
            for k,(lo,hi) in enumerate(a.gain_intervals()):
                if a.frequency_lower[k]<=d[k]<=a.frequency_upper[k]:
                    assert lo-1e-9<=g[k]/d[k]<=hi+1e-9
        def unavailable(count):
            raise AssertionError("panel accessed without purchase")
        old=a.deploy(5.,unavailable,rng)
        assert not old.purchased
        assert not a.deploy(0.,unavailable,rng,cap=0.).purchased
        no_calls+=2
        values=0.
        for j,prob in enumerate(binom.pmf(np.arange(m+1),m,(1+theta)/2)):
            observed=[]
            def reader(total):
                assert total==m
                observed.append(total)
                return j
            decision=a.deploy(0.,reader,rng)
            assert len(observed)==int(decision.purchased)
            assert decision.purchased==(a.value_bound_change()>0)
            calls+=len(observed)
            for k,(x,y) in enumerate(CELLS):
                point=decision.positive_probability(x,y)
                assert -1e-13<=point<=1+1e-13
                assert abs(point-(decision.switch[k] if x*y>0 else 1-decision.switch[k]))<1e-12
            values+=prob*score(g,np.array(decision.switch))
        loss0=score(g,np.array(old.switch))
        for fee in (0.,.04,.25):
            for cap in (0.,.3,1.):
                prob=a.purchase_probability(fee,cap)
                assert prob<=cap
                if prob>0:
                    bought+=1
                risk=(1-prob)*loss0+prob*(values+fee)
                if check:
                    assert risk<=a.upper_regret(fee,cap)+1e-9
                tests+=1
        if it<20:
            for integer_price in (0,1):
                exact=plan(tables,n,integer_price,m).gain_intervals()
                float_case=plan(tables,n,float(integer_price),m).gain_intervals()
                np.testing.assert_allclose(exact,float_case,rtol=0,atol=1e-15)
    assert conditions>200 and calls>0 and bought>0
    print("Conditional panel costs",tests,"coverage events",conditions,
          "purchases with positive probability",bought,
          "reader calls checked",calls,"forced skips",no_calls)


def negative_control():
    # The true law has E Z=.8 and all other nonconstant moments zero.
    # This possible (rare) old archive permits every gain yet misses E Z.
    data=np.repeat(PHI*128,512,axis=0)
    p=plan(data,128,.1,4096)
    true_mean=np.array([0.,0.,.8,0.,0.,0.])
    true_gain=np.array([.7,-.9,-.9,.7])
    assert np.all((p.lower<=true_gain)&(true_gain<=p.upper))
    assert not p.covers_moments(true_mean,0.)
    assert p.purchase_probability(.04)==1 and (p.risk>p.after).all()
    wrong_chance=binom.sf(2252,4096,.5)
    # At G average -0.1, a common switch probability increases regret.
    actual=.35+.04+.1*wrong_chance
    assert actual>p.upper_regret(.04)
    print("Gain-only negative control",actual,p.upper_regret(.04))


if __name__=="__main__":
    negative_control()
    masks()
    exact_ternary()
    purchasing()
