"""Numerical illustrations of the analytic coding bounds for a uniform sphere.

Uses the cap radius tau, with no fitted parameters or external files.
Rounding is an illustration; the proof of the code size gap is analytic.
"""
from math import ceil, exp, floor, log, log2, pi, sin
from scipy.special import betaln, hyp2f1
import csv
import sys

from geometry_check import Caps


def log_cap(p,tau):
    # F = B_x(a,1/2) / (2 B(a,1/2)), x=sin(tau)^2.
    # Keep the tiny power x**a in logs.
    a=(p-1)/2
    x=sin(tau)**2
    return a*log(x)-log(2*a)+log(hyp2f1(a,.5,a+1,x))-betaln(a,.5)


def illustration(p,eps,delta):
    if p<3 or min(eps,delta)<0 or not 0<eps+delta<=1/64:
        raise ValueError
    caps=Caps(p,order=112)
    tau=caps.radius(eps,delta)
    refined=Caps(p,order=192).radius(eps,delta)
    if eps==0:
        assert abs(tau-pi*delta)<1e-11
    assert abs(tau/refined-1)<1e-9
    mass=log_cap(p,refined)
    if mass>-500:
        assert abs(mass-log(caps.area(refined)))<1e-10
    lower=(-mass-(1 if delta>0 else 0))/log(2)
    upper=(-mass+log(11.152))/log(2)
    assert ceil(upper)-ceil(lower)<=5
    return (p,eps,delta,f"{refined:.13g}",f"{-mass/log(2):.12g}",
            ceil(lower),ceil(upper))


if __name__=="__main__":
    w=csv.writer(sys.stdout,lineterminator="\n")
    w.writerow(("dimension","abstain","wrong","tau_radians","log2_cap_inverse",
                "lower_bits","upper_bits"))
    for p in (8,32,64,128,256,512):
        for eps,delta in ((0.,.01),(.009,.001),(.009999,.000001),(.01,0.)):
            w.writerow(illustration(p,eps,delta))
