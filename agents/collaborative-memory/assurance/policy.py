"""Bounds and decisions given an archive of six aggregate sign counts.

Inputs are sums ordered x, y, z, xy, xz, yz. No complete row or market
parameter enters planning. A call to the returned plan can optionally
use the approved audit panel's average. Prices are in hits per request.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from math import comb, log, sqrt

import numpy as np


CELLS = tuple(product((-1, 1), repeat=2))
ATOMS = tuple(product((-1, 1), repeat=3))
PHI = np.array([(x,y,z,x*y,x*z,y*z) for x,y,z in ATOMS])
F = np.array([x*y*z for x,y,z in ATOMS])
# Four times the unconditional contribution in each context.
CONTRAST = np.array([(0,0,x*y,0,y,x) for x,y in CELLS])
FREQUENCY = np.array([(x,y,0,x*y,0,0) for x,y in CELLS])
COMPLEMENTS = np.array([[0,5],[1,4],[2,3]])
ROUNDING = 1e-11


def net(t, mu, price):
    return t + CONTRAST@mu - price*(1 + FREQUENCY@mu)


@lru_cache(None)
def fair_laplace(n, rate):
    # For a fair sign sum H, compute 1 - E exp(-rate H²/n).
    # Integer binomial coefficients are used to generate the probabilities.
    p = np.array([comb(n,j)/2**n for j in range(n+1)])
    squares = (n-2*np.arange(n+1,dtype=float))**2/n
    return float(p@(-np.expm1(-rate*squares)))


def means_ci(counts, n, ell):
    """Invert a pair of nonnegative product tests in each coordinate."""
    hist = np.array([np.bincount((n+col)//2,minlength=n+1) for col in counts.T])
    hist = np.vstack([hist,hist[:,::-1]])
    support = np.linspace(-1,1,n+1)[None,:]
    lower = np.full(len(hist),-1.)
    upper = np.ones(len(hist))
    for _ in range(40):
        mid=(lower+upper)/2
        # Evaluate the entire product in logs. Midpoints are strictly interior.
        logs = np.log1p((support-mid[:,None])/2)
        reject = (hist*logs).sum(axis=1)>ell
        lower=np.where(reject,mid,lower)
        upper=np.where(reject,upper,mid)
    ends=np.maximum(-1,lower-ROUNDING)
    return ends[:6],-ends[6:]


def upper_squares(sums, n, ell):
    """Each column sums a ternary row. Allocate two events to centered,
    and one to uncentered. The uncentered test here requires even n.
    """
    b=len(sums)
    y=sums/n
    value=y.mean(axis=0)**2+n*y.var(axis=0)
    lam=min(.125,sqrt(ell/(2*b)))
    corrected=value+2*(ell+log(2))/b
    a=-np.expm1(-lam*corrected-ell/b)/(-np.expm1(-lam*(1-4*lam)))
    if n%2:
        return np.minimum(1,a+ROUNDING)
    raw=(sums.astype(float)**2).mean(axis=0)/n
    rate=min(.5,sqrt(2*ell/(3*b)))
    u=-np.expm1(-rate*raw-ell/b)/fair_laplace(n,rate)
    return np.minimum(1,np.minimum(a,u)+ROUNDING)


def aggregate(counts,n,alpha=.05):
    """Return the six empirical means and joint confidence box for seven moments."""
    if not 0<alpha<1:
        raise ValueError("alpha must be strictly between zero and one")
    if type(n) is not int or n<1:
        raise ValueError("n must be a positive integer")
    y=np.asarray(counts)
    if y.ndim!=2 or y.shape[1]!=6 or len(y)<2 or y.dtype.kind not in "iu":
        raise ValueError("supply a B by 6 integer matrix for B >= 2")
    if np.any(y>n) or np.any(y< -n) or np.any((n-y)%2):
        raise ValueError("invalid sign count")
    y=y.astype(np.int64, copy=False)
    ell=log(30/alpha)
    lo,hi=means_ci(y,n,ell)
    mu=y.mean(axis=0)/n
    a,d=y[:,COMPLEMENTS[:,0]],y[:,COMPLEMENTS[:,1]]
    upper=upper_squares(np.column_stack([(a+d)//2,(a-d)//2]),n,ell)
    high=2*min(upper[:3])-1
    low=1-2*min(upper[3:])
    # A nonnegative profile law must have all eight Walsh inversions >=0.
    cap=1+np.maximum(PHI*lo,PHI*hi).sum(axis=1)
    high=min(high,min(cap[F<0]))
    low=max(low,-min(cap[F>0]))
    if low>high or np.any(lo>hi):
        return mu, np.full(6,-1.),np.ones(6),-1.,1.
    return mu,lo,hi,float(low),float(high)


def expected_loss_bound(left,right):
    """Endpoint regret and equalizing switch probability per scaled cell."""
    u=np.maximum(-left,0.)
    v=np.maximum(right,0.)
    prob=np.divide(v,u+v,out=np.zeros_like(v),where=u+v>0)
    return u*prob,prob


@dataclass
class Plan:
    price: float
    mean: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    probability: np.ndarray
    current_loss: np.ndarray
    audited_loss: np.ndarray
    cells_to_update: np.ndarray
    threshold: float

    def choose(self,fee):
        if not np.isfinite(fee) or fee<0:
            raise ValueError("fee must be finite and nonnegative")
        return fee<self.threshold

    def forecast(self,fee):
        """Upper bound on expected regret inclusive of a potential audit fee."""
        return self.current_loss.sum()/4 - max(self.threshold-fee,0.)

    def execute(self,fee,audit_mean=None):
        if not self.choose(fee):
            return self.probability.copy()
        if audit_mean is None or not -1<=audit_mean<=1:
            raise ValueError("this plan requires the independent audit mean")
        plug=net(audit_mean,self.mean,self.price)>1e-13
        return np.where(self.cells_to_update,plug,self.probability)


def build(mu,lo,hi,tlo,thi,price,audit_size):
    if not 0<=price<=1 or type(audit_size) is not int or audit_size<1:
        raise ValueError("provide price in [0,1] and a positive audit_size")
    a=CONTRAST-price*FREQUENCY
    center=a@mu-price
    base_lo=np.minimum(a*lo,a*hi).sum(axis=1)-price
    base_hi=np.maximum(a*lo,a*hi).sum(axis=1)-price
    left=base_lo+tlo
    right=base_hi+thi
    loss,prob=expected_loss_bound(left,right)
    after=1/sqrt(audit_size)+1e-13+np.maximum(np.abs(base_lo-center),np.abs(base_hi-center))
    update=after<loss
    threshold=float(np.maximum(loss-after,0.).sum()/4)
    return Plan(price,mu,left,right,prob,loss,after,update,threshold)


def plan(counts,n,price,audit_size,alpha=.05):
    """Public API. Acquire a new audit only if the bound improves after cost."""
    return build(*aggregate(counts,n,alpha),price,audit_size)


def common_model(y,n):
    """Common-law plug-in estimate and the diagonal diagnostic, in the same units."""
    means=y/n
    pairs=means[:,COMPLEMENTS[:,0]]
    others=means[:,COMPLEMENTS[:,1]]
    covariance=(pairs-pairs.mean(axis=0))*(others-others.mean(axis=0))
    scale=(n-1)*len(y)/(len(y)-1)
    t=(pairs*others+scale*covariance).mean()
    diag=(means**2).mean()+scale*means.var(axis=0).mean()-1
    return float(np.clip(t,-1,1)),float(np.clip(diag,0,1))


def max_entropy(mu):
    """Find the entropy maximum on the interval of feasible third moments."""
    cap=1+PHI@mu
    left=-min(cap[F>0])
    right=min(cap[F<0])
    if right+1e-10<left:
        raise ValueError("infeasible pair table")
    if right-left<1e-13:
        return float((left+right)/2)
    for _ in range(46):
        t=(left+right)/2
        slope=F@np.log(np.maximum(cap+F*t,1e-300))
        if slope>0:
            right=t
        else:
            left=t
    return float((left+right)/2)
