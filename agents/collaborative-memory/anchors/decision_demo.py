"""From aggregate counts to four decisions before the target response.

The planner receives a model box, a price, and tables of signs and pairs.
The simulation and scoring functions use the unreleased population. The
three boxes are specified before looking at the data, and are different
possible levels of available knowledge. They are not inferred from samples.
"""

from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from archive import Design, inspect


N = 128
B = 4096
SEED = 3126578
PRICE = Q(1,10)
# x, y, z, xy, xz, yz
MEAN = (Q(0), Q(0), Q(42,100), Q(0), Q(8,100), Q(0))
THETA = Q(15,100)
MODES = {"wide": ("1/10",)*6, "narrow": ("3/100",)*6,
         "one_fixed": ("3/100",)*5+("0",)}
ROWS = list(product((-1,1),repeat=3))
FEATURES = [(x,y,z,x*y,x*z,y*z) for x,y,z in ROWS]
PAYOFF = [x*y*z for x,y,z in ROWS]


def configuration(widths):
    def distribution(row):
        return (1+sum(a*w for a,w in zip(row,MEAN,strict=True)))/8
    return dict(features=FEATURES, payoff=PAYOFF, n=N, markets=B, order=2,
                reference=[str(distribution(row)) for row in FEATURES],
                directions=[[str(Q(x,8)) for x in col]
                            for col in (*zip(*FEATURES),PAYOFF)],
                widths=(*widths,"1"), alpha="1/40", price=str(PRICE))


def sample_tables(seed):
    rng=np.random.default_rng(seed)
    drift=rng.integers(2,size=(B,5))*2-1
    mu=np.tile(np.array(MEAN,dtype=float),(B,1))
    mu[:,:5]+=drift*.02
    p=(1+mu@np.array(FEATURES).T+float(THETA)*np.array(PAYOFF))/8
    assert p.min()>0
    np.testing.assert_allclose(p.sum(axis=1),1.,atol=1e-13)
    rows=rng.multinomial(N,p)
    return rows@np.array(FEATURES)


def truth(x,y):
    # Averaged over the market law, conditional on these two answers.
    # The fresh market is independent, all five drift signs are fair.
    mean=[(1+sum(a*w for a,w in zip(f,MEAN,strict=True))+g*THETA)/8
          for f,g in zip(FEATURES,PAYOFF,strict=True)]
    cells=[j for j,row in enumerate(ROWS) if row[:2]==(x,y)]
    assert sum(mean[j] for j in cells)==Q(1,4)
    return sum(mean[j]*PAYOFF[j] for j in cells)*4


def summarize(tables):
    return [{"sums":[int(x) for x in row],"count":n}
            for row,n in sorted(Counter(map(tuple,tables)).items())]


def rules(spec,tables,price):
    # This procedure knows neither THETA nor the latent drift distribution.
    result=inspect(spec,summarize(tables),price,Q(1,40))
    theta=float(Q(result["estimate"]))
    left,right=(float(Q(s)) for s in result["interval"])
    radius=max(theta-left,right-theta)
    estimates=tables.mean(axis=0)/spec.n
    prior=np.array(spec.base,dtype=float)@np.array(spec.phi)
    widths=np.array(spec.widths[:-1],dtype=float)
    estimates=np.clip(estimates,prior-widths,prior+widths)
    # Simultaneous concentration. For each sign the random market mean
    # has width 2h. Conditional on it the sample mean has n independent
    # bounded summands. Use the smaller of a model bound and the radius.
    errors=np.minimum(2*widths,np.sqrt(2*(1/spec.n+widths**2)*log(12*40)/spec.markets))
    lower=np.maximum(prior-widths,estimates-errors)
    upper=np.minimum(prior+widths,estimates+errors)
    for x,y in product((-1,1),repeat=2):
        # Buy switches the default -xy to +xy. Net advantage conditional
        # on the two answers is a ratio. Every sign has a known index.
        den=np.array([x,y,0,x*y,0,0])
        num=np.array([0,0,x*y,0,y,x])
        def bounds(v):
            return float(np.minimum(v*lower,v*upper).sum()),float(np.maximum(v*lower,v*upper).sum())
        d0,d1=bounds(den)
        n0,n1=bounds(num)
        denom=1+float(den@estimates)
        point=(theta+float(num@estimates))/denom if denom>0 else 0.
        point=np.clip(point,-1.,1.)
        if 1+d0<=0:
            lo,hi=-1.,1.
        else:
            corners=[u/z for u in (left+n0,right+n1) for z in (1+d0,1+d1)]
            lo=max(-1.,min(corners))
            hi=min(1.,max(corners))
            if lo>hi:
                lo,hi=-1.,1.
        answer="buy" if lo>price else ("skip" if hi<price else "unresolved")
        yield dict(x=x,y=y,offer=answer,
                   expected_gain=point,lower=lo,upper=hi,price=float(price),
                   theta=theta,theta_radius=radius,index=sqrt(float(Q(result["rank_index_squared"]))),
                   mae_bound=float(Q(result["mean_absolute_error_bound"])),
                   theta_rule=json.dumps(result["polynomial"],separators=(",",":")))


def evaluate(tables):
    for mode,widths in MODES.items():
        spec=Design.read(configuration(widths))
        for entry in rules(spec,tables,PRICE):
            actual=truth(entry["x"],entry["y"])
            yield dict(mode=mode,**entry,truth=float(actual),
                       covers=entry["lower"]<=actual<=entry["upper"],
                       best="buy" if actual>PRICE else "skip")


if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--out",type=Path,default=Path("decisions.csv"))
    cli.add_argument("--export",type=Path,help="optional directory for aggregate-only input examples")
    args=cli.parse_args()
    tables=sample_tables(SEED)
    result=list(evaluate(tables))
    with args.out.open("w", newline="") as stream:
        writer=csv.DictWriter(stream,list(result[0]),lineterminator="\n")
        writer.writeheader()
        for row in result:
            writer.writerow({k:f"{v:.10g}" if isinstance(v,float) else v for k,v in row.items()})
    if args.export:
        args.export.mkdir(exist_ok=True,parents=True)
        for mode,widths in MODES.items():
            spec=dict(configuration(widths),tables=summarize(tables))
            (args.export/(mode+".json")).write_text(json.dumps(spec,separators=(",",":"))+"\n")
