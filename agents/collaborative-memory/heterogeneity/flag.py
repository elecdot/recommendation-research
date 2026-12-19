"""One-bit extension of two fixed counters and a finite testing separation.

Scores and market releases are synthetic. No fitting data or external inputs.
"""
import argparse
from fractions import Fraction as F
import json
from math import comb, isqrt
from pathlib import Path
from operator import index

from tail import binomial_cdf, certified, cutoff, tails, trial


def retain(pairs,k):
    """Two threshold counts and a flag updated once per incoming market."""
    minus=plus=B=0
    flag=False
    for u,v in pairs:
        u,v=index(u),index(v)
        assert (u-v)%2==0
        minus+=abs(u-v)>=2*k
        plus+=abs(u+v)>=2*k
        flag |= (u-v!=0 and u+v!=0)
        B+=1
    return minus,plus,flag,B


def width(B):
    """Fixed width conditional on the number of markets."""
    return ((B+1)**2+(B+1)*(B+2)//2-1).bit_length()


def pack(summary):
    minus,plus,flag,B=summary
    assert 0<=min(minus,plus)<=max(minus,plus)<=B
    if flag:
        code=(B+1)*(B+2)//2+minus*(B+1)+plus
    else:
        t=minus+plus
        assert t<=B
        code=t*(t+1)//2+minus
    return format(code,f"0{width(B)}b")


def unpack(bits,B):
    if len(bits)!=width(B) or set(bits)-{"0","1"}:
        raise ValueError("invalid binary code")
    rank=int(bits,2)
    T=(B+1)*(B+2)//2
    if rank<T:
        t=(isqrt(1+8*rank)-1)//2
        minus=rank-t*(t+1)//2
        return minus,t-minus,False,B
    if rank>=T+(B+1)**2:
        raise ValueError("unused codeword")
    minus,plus=divmod(rank-T,B+1)
    return minus,plus,True,B


def decide(n,k,summary,price=F(0),alpha=F(1,20)):
    """Sign above, below, or unresolved for a given price, in units of hit rate."""
    m,p,flag,B=summary
    price,alpha=F(price),F(alpha)
    assert 1<=k<=n and B>0 and -1<=price<=1 and 0<alpha<1
    assert 0<=min(m,p)<=max(m,p)<=B
    if flag:
        return 0
    scale=min(F(1,4),tails(n,k))
    pos=certified(B,scale*(1-price)/2,m,alpha/2)
    neg=certified(B,scale*(1+price)/2,p,alpha/2)
    return int(pos)-int(neg)


def joint(n,k,theta):
    """Market law p_theta(x)=(1+theta*xyz)/8."""
    r=F(1+theta)/2
    return sum(comb(n,j)*r**j*(1-r)**(n-j)*tails(j,k)*tails(n-j,k)
               for j in range(n+1))


def example():
    n,k,B=32,10,1024
    q=tails(n,k)
    theta,d=-F(1,4),F(1,4)
    plus,minus=3*q/4,q/4
    s1=trial(n,k,F(1,2)*(1+theta),F(0))
    s2=trial(n,k,F(1,2)*(1-theta),F(0))
    cap=trial(n,k,F(1),d)
    lam=(cap-q)/(cap-s1-s2)
    x,y=(plus-lam*s1)/cap,(minus-lam*s2)/cap
    assert min(lam,x,y)>0 and lam+x+y==1
    assert lam*s1+x*cap==plus and lam*s2+y*cap==minus
    alternative=lam*theta+x-y
    assert F("-.02735") < alternative < F("-.02734")
    assert q==F(236618693,2147483648)
    # All terms except the interior source have at most one active direction.
    cross=lam*joint(n,k,theta)
    v=plus*minus*(1-plus)*(1-minus)
    r2=max((plus*minus)**2,(cross-plus*minus)**2)/v
    diff2=cross**2/v
    tv2=diff2*(1+r2)/(4*(1-r2)**3)
    assert r2<1
    high=F(1,20)
    cap_prob=F(1,20)+F(1,500)
    assert tv2<F(".001322")**2<(cap_prob-high)**2
    l=cutoff(B,q/2,F(1,40))
    wrong=binomial_cdf(B,plus,l)
    correct=binomial_cdf(B,minus,l)
    assert q<F(1,4) and l==42 and correct-wrong>F("0.99492")
    assert binomial_cdf(B,q/2,l)<=F(1,40)<binomial_cdf(B,q/2,l+1)
    small=tails(n,1)
    assert all(tails(j,1)>=small*F(j,n) for j in range(n+1))
    simpler=cutoff(B,small/2,F(1,40))
    fail=1-binomial_cdf(B,small/4,simpler)+binomial_cdf(B,3*small/4,simpler)
    assert simpler==408 and fail<F("1.41e-40")
    return dict(n=n,k=k,B=B,alpha=float(high),target=float(F(1,2)),
                other_target=float(alternative),dominant_mass=float(lam),
                biased_positive=float(x),biased_negative=float(y),
                q=float(q),biased_tail=float(cap),
                plus_rate=float(plus),minus_rate=float(minus),joint_rate_alt=float(cross),
                rho0=float(-plus*minus)/float(v)**.5,
                rho1=float(cross-plus*minus)/float(v)**.5,tv_bound=float(tv2)**.5,
                positive_upper_without_flag=float(cap_prob),cutoff=l,
                size_each=float(binomial_cdf(B,q/2,l)),
                correct_lower=float(correct-wrong),
                separate_counter_bits=2*B.bit_length(),
                packed_bound=width(B),only_decisions_bound=((B+1)*(B+2)//2).bit_length(),
                nonzero_q=float(small),nonzero_cutoff=simpler,nonzero_failure_upper=float(fail))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    result=example()
    for B in (1,2,3,16,128,1024):
        for i in range(B+1):
            for j in range(B+1):
                for f in ([True,False] if i+j<=B else [True]):
                    assert unpack(pack((i,j,f,B)),B)==(i,j,f,B)
    print(result)
    if args.out:
        args.out.write_text(json.dumps(result,indent=2)+"\n")
