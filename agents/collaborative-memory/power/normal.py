"""Quadrature in the limiting, sd-calibrated normal experiment."""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri

ALPHA = .05
H = 2
Z = ndtri(1 - ALPHA)


def compute(s, m, nodes=96):
    x,w = np.polynomial.legendre.leggauss(nodes)
    width = math.log(1/s) / (m-1)
    factor = np.exp(x * width / 2)
    cdf = lambda b,h: float(w @ ndtr(h - b*factor) / 2)
    b = brentq(lambda b:cdf(b,0)-ALPHA, 0, Z*math.exp(width/2)+1, xtol=2e-15)
    size = cdf(b,0)
    power = cdf(b,H)
    beta = ndtr(H-Z)
    loss = beta-power
    phi = math.exp(-(Z-H)**2/2)/math.sqrt(2*math.pi)
    limit = H*Z**2*phi*(math.log(1/s)**2)/24
    assert abs(size-ALPHA) < 1e-13 and loss>0
    return dict(s=s,m=m,z=Z,h=H,b=b,size=size,power=power,beta=beta,loss=loss,
                scaled=loss*m*m,limit=limit,ratio=loss*m*m/limit)


if __name__ == "__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    rows=[]
    for s in [1/8,1/80,1/800]:
        for i in (1,2,3,4,5,6,7,8,9,10):
            row=compute(s,2**i)
            other=compute(s,2**i,180)
            assert abs(row["loss"]-other["loss"])<1e-12
            rows.append(row)
            if s==1/80:
                print(i, row["power"], row["scaled"],row["ratio"])
        assert abs(rows[-1]["ratio"]-1)<.003
    if args.out:
        with args.out.open("w") as handle:
            writer=csv.DictWriter(handle, fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            for r in rows:
                writer.writerow({k:format(v,".11g") for k,v in r.items()})
