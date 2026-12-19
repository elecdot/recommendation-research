"""Decision from aggregate reports before new target responses.

Default synthetic examples are diagnostic, not a new independent evaluation.
To use a file, pass --reports PATH --n N --markets B. Column order is fixed
by the named fields even if the order in the CSV differs.
"""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

from context_tail import retain, intervals, recommend

HEADER = ("X","Y","Z","YZ","XZ","XY")
EXAMPLES = ("direction", "opposite", "popular", "partial", "weak")
SEED = 3229849


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f)
        if sorted(reader.fieldnames or [])!=sorted(HEADER):
            raise ValueError(f"expected exactly the columns {HEADER}")
        for r in reader:
            if None in r:
                raise ValueError("surplus fields")
            yield tuple(int(r[key]) for key in HEADER)


def simulate(name):
    import numpy as np
    from tail_loss import sources, CUBE

    n,B=811,4096
    rng=np.random.default_rng([SEED, EXAMPLES.index(name)])
    x=np.array(CUBE)
    features=np.column_stack((x,x*x.prod(axis=1)[:,None]))
    parity=x.prod(axis=1)
    if name in ("direction","opposite","weak"):
        if name=="weak":
            n,B,d=101,1024,F(1,20)
        else:
            d=F(1,30)
        side=-1 if name=="opposite" else 1
        models=sources(n,d,side)
        p=[]
        for m in models:
            signed=np.array([float(m[i]) for i in (1,2,4,6,5,3)])
            p.append((1+features@signed+float(m[7])*parity)/8)
    else:
        mz,t=(.65,.10) if name=="popular" else (.35,.20)
        p=[(1+mz*x[:,2]+t*parity)/8]
    p=np.array(p)
    assert np.min(p)>0 and np.allclose(p.sum(axis=1),1.)
    released=rng.multinomial(n,p[rng.integers(0,len(p),size=B)])@features
    return retain(released,n,B)


def pair(lo,hi):
    """Round outwards in hits per 1,000 requests to three decimal places."""
    return [int(lo*1_000_000//1)/1000, -int((-hi)*1_000_000//1)/1000]


def report(a,price,level=F(1,20)):
    price,level=F(price),F(level)
    if price<0 or not 0<level<1:
        raise ValueError("need a nonnegative price and error probability in (0,1)")
    # The inversion precision is fixed for this finite illustration.
    ci=intervals(a,None,level,bits=12)
    decision=recommend(ci,price)
    result=dict(n=a.n,markets=a.B,threshold=a.k,retained_sign_totals=dict(zip(HEADER,a.totals)),
                minus_count=a.below,plus_count=a.above,simultaneous_level=float(1-level),
                price_per_1000=float(price*1000),cells=[])
    for key,(ml,mr,lo,hi) in ci.items():
        result["cells"].append(dict(
            x=key[0], y=key[1], old=-key[0]*key[1], candidate=key[0]*key[1],
            context_lower_per_1000=pair(ml,mr)[0],
            hit_gain_per_1000=pair(lo,hi),net_gain_per_1000=pair(lo-price,hi-price),
            action=decision[key]))
    return result


def parse():
    cli=argparse.ArgumentParser(description=__doc__)
    source=cli.add_mutually_exclusive_group()
    source.add_argument("--example",choices=EXAMPLES+("all",),default="partial")
    source.add_argument("--reports",type=Path)
    cli.add_argument("--price",type=F,default=F(1,20))
    cli.add_argument("--alpha",type=F,default=F(1,20))
    cli.add_argument("--n",type=int)
    cli.add_argument("--markets",type=int)
    args=cli.parse_args()
    if args.reports:
        if args.n is None or args.markets is None:
            cli.error("--reports requires --n and --markets")
        return report(retain(rows(args.reports),args.n,args.markets),args.price,args.alpha)
    if args.n is not None or args.markets is not None:
        cli.error("sample sizes in the synthetic examples are fixed")
    names=EXAMPLES if args.example=="all" else (args.example,)
    return {name:report(simulate(name),args.price,args.alpha) for name in names}


if __name__=="__main__":
    print(json.dumps(parse(),indent=2,allow_nan=False))
