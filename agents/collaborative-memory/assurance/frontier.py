"""Joint finite and asymptotic rule. Developed after the frozen test.

The old archive contains six feature sums per market. The object returned
by plan() is fixed before data for a new panel are acquired. deploy()
invokes a panel reader only after an actual purchase and stores four
switch probabilities. No users or outcome records are written out.
"""

from dataclasses import dataclass
from math import log, sqrt

import numpy as np

from policy import (CELLS, COMPLEMENTS, CONTRAST, F, FREQUENCY, PHI,
                    expected_loss_bound, fair_laplace, means_ci)


def validate(data,n):
    a=np.asarray(data)
    if type(n) is not int or n<1:
        raise ValueError("a common positive integer market size is required")
    if a.ndim!=2 or a.shape[1]!=6 or len(a)<2 or a.dtype.kind not in 'iu':
        raise ValueError("supply B by 6 integer counts with B>=2")
    if n>=2**60 or a.max()>n or (a.dtype.kind=='i' and a.min() < -n):
        raise ValueError("feature sums out of range")
    a=a.astype(np.int64, copy=False)
    singles=n+a[:,:3]
    numer=n+a[:,3:]+a[:,[0,0,1]]+a[:,[1,2,2]]
    if np.any(singles%2) or np.any(numer%4):
        raise ValueError("nonintegral binary counts")
    x,y,z=(singles//2).T
    xy,xz,yz=(numer//4).T
    lo=np.maximum(0,np.maximum(xy+xz-x,np.maximum(xy+yz-y,xz+yz-z)))
    hi=np.minimum(n-x-y-z+xy+xz+yz,np.minimum(xy,np.minimum(xz,yz)))
    if (lo>hi).any():
        raise ValueError("feature sums admit no matching histogram")
    return a


def upper(sums,n,ell):
    """Combine multiple tests for the SAME scalar by nested lower tails."""
    b=len(sums)
    y=sums/n
    w=y.mean(axis=0)**2+n*y.var(axis=0)
    centered=w+2*(1.-1./n)*(ell+log(2))/b
    raw=(sums.astype(float)**2).mean(axis=0)/n
    c=3-2/n
    ceiling=np.ones(sums.shape[1])
    for j in range(-3,5):
        rate=2.**j/sqrt(b)
        denom=-np.expm1(-rate*c)/c
        candidate=-np.expm1(-rate*centered-ell/b)/denom
        ceiling=np.minimum(ceiling,candidate)
        if n%2==0 and n<=4096:
            alt=-np.expm1(-rate*raw-ell/b)/fair_laplace(n,rate)
            ceiling=np.minimum(ceiling,alt)
    return np.minimum(1.,ceiling+1e-11)


def rectangle(data,n,alpha,bet=True):
    x=validate(data,n)
    if not 0<alpha<1:
        raise ValueError("alpha must be strictly between zero and one")
    ell=log(42/alpha)
    mean=x.mean(axis=0)/n
    eps=sqrt(2*ell/len(x))
    lo=np.maximum(-1.,mean-eps)
    hi=np.minimum(1.,mean+eps)
    if bet:
        wager_lo,wager_hi=means_ci(x,n,ell)
        lo=np.minimum(mean,np.maximum(lo,wager_lo))
        hi=np.maximum(mean,np.minimum(hi,wager_hi))
    a,b=x[:,COMPLEMENTS[:,0]],x[:,COMPLEMENTS[:,1]]
    bounds=upper(np.column_stack(((a+b)//2,(a-b)//2)),n,ell)
    left=1-2*float(np.min(bounds[3:]))
    right=2*float(np.min(bounds[:3]))-1
    if right<left:
        left=right=(left+right)/2
    caps=1+np.maximum(PHI*lo,PHI*hi).sum(axis=1)
    tlo=max(-1.,-float(min(caps[F>0])))
    thi=min(1.,float(min(caps[F<0])))
    # Empirical cell frequencies are a feasible extension of the
    # estimated low-order moments. Widen by a rounding tolerance.
    tlo-=1e-12
    thi+=1e-12
    if thi<tlo:
        raise ArithmeticError("the empirical pair table has no feasible completion")
    return mean,lo,hi,max(tlo,min(thi,left)),max(tlo,min(thi,right))


@dataclass(frozen=True)
class Recommendation:
    purchased: bool
    switch: tuple

    def positive_probability(self,x,y):
        """Probability of predicting Z=+1 on this input."""
        prob=self.switch[CELLS.index((x,y))]
        return prob if x*y>0 else 1-prob


@dataclass(frozen=True)
class PurchasePlan:
    audit_size: int
    price: float
    alpha: float
    lower: np.ndarray
    upper: np.ndarray
    probability: np.ndarray
    frequency_lower: np.ndarray
    frequency_upper: np.ndarray
    base: np.ndarray
    radius: np.ndarray
    risk: np.ndarray
    after: np.ndarray
    theta: tuple
    mean_lower: np.ndarray
    mean_upper: np.ndarray

    def covers_moments(self,mean,theta):
        """Verification helper, requiring the true mean law in a test."""
        return bool(np.all((self.mean_lower<=mean)&(mean<=self.mean_upper))
                    and self.theta[0]<=theta<=self.theta[1])

    def value_bound_change(self):
        """Improvement of two bounds. It is not a point estimate of utility."""
        return float(np.maximum(self.risk-self.after,0.).mean())

    def purchase_probability(self,fee,cap=1.):
        if not np.isfinite(fee) or fee<0 or not 0<=cap<=1:
            raise ValueError("use fee >= 0 and a purchase cap in [0,1]")
        return cap if self.value_bound_change()>fee else 0.

    def upper_regret(self,fee,cap=1.):
        p=self.purchase_probability(fee,cap)
        return float(self.risk.mean()-p*(self.value_bound_change()-fee))

    def gain_intervals(self):
        """Conditional switch gains after the switch price, before panel costs."""
        lo=np.full(4,-(1+self.price),dtype=float)
        hi=np.full(4,1-self.price,dtype=float)
        supported=self.frequency_lower>0
        a=self.frequency_lower[supported]
        b=self.frequency_upper[supported]
        l,u=self.lower[supported],self.upper[supported]
        lo[supported]=np.maximum(lo[supported],np.minimum(l/a,l/b))
        hi[supported]=np.minimum(hi[supported],np.maximum(u/a,u/b))
        return tuple((float(x),float(y)) if x<=y else (-(1+self.price),1-self.price)
                     for x,y in zip(lo,hi,strict=True))

    def deploy(self,fee,read_audit_positives,rng,cap=1.):
        # read_audit_positives(M) returns the integer count of positive
        # product bits in M fresh independent markets.
        prob=self.purchase_probability(fee,cap)
        if prob==0 or (prob<1 and rng.random()>=prob):
            return Recommendation(False,tuple(map(float,self.probability)))
        m=self.audit_size
        count=read_audit_positives(m)
        if not isinstance(count,(int,np.integer)) or not 0<=count<=m:
            raise ValueError("invalid number of positive audit bits")
        action=(2*int(count)/m-1+self.base)>1e-13
        return Recommendation(True,tuple(map(float,np.where(
            self.after<self.risk,action,self.probability))))


def plan(counts,n,price,audit_size,alpha=.05,bet=True):
    """Select a policy for a subsequent request in a fresh market."""
    if not 0<=price<=1 or type(audit_size) is not int or audit_size<1:
        raise ValueError("need a switch price in [0,1] and a positive audit_size")
    mean,lo,hi,tlo,thi=rectangle(counts,n,alpha,bet)
    a=CONTRAST-price*FREQUENCY
    base=a@mean-price
    ll=np.minimum(a*lo,a*hi).sum(axis=1)-price
    lu=np.maximum(a*lo,a*hi).sum(axis=1)-price
    error=np.maximum(base-ll,lu-base)
    dlow=np.maximum(0.,1+np.minimum(FREQUENCY*lo,FREQUENCY*hi).sum(axis=1))
    dhigh=np.minimum(4.,1+np.maximum(FREQUENCY*lo,FREQUENCY*hi).sum(axis=1))
    lower=np.clip(tlo+ll,-(1+price)*dhigh,(1-price)*dhigh)
    upper_gain=np.clip(thi+lu,-(1+price)*dhigh,(1-price)*dhigh)
    risk,prob=expected_loss_bound(lower,upper_gain)
    after=1/sqrt(audit_size)+error+1e-13
    return PurchasePlan(audit_size,price,alpha,lower,upper_gain,prob,
                        dlow,dhigh,base,error,risk,after,(tlo,thi),lo,hi)
