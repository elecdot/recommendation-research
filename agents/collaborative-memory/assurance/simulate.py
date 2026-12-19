"""Frozen synthetic test, protocol 5e64b49. No external data."""
from argparse import ArgumentParser
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.special import bdtrc

from policy import (COMPLEMENTS, CONTRAST, F, FREQUENCY, PHI, aggregate, build,
                    common_model, max_entropy, net)


SEED=616807
N=128
B=4096
PRICE=.10
FEES=(.04,0.,.01,.10,.25)
NAMES=("common_positive","common_negative","two_adverse_positive",
       "two_adverse_negative","cancel_positive","cancel_negative",
       "mixed_prefix","below_price","above_price","dirichlet_0",
       "dirichlet_002","dirichlet_010","dirichlet_050","dirichlet_1")
METHODS=("certified","never","always","maxent","plug","default","popular","diagonal")


def mixture(i,rep,rng):
    if i>=9:
        strength=(0.,.02,.10,.50,1.)[i-9]
        center=rng.dirichlet(np.ones(8))
        q=rng.dirichlet(np.ones(8),8)
        return (1-strength)*center+strength*q
    t=(.35 if i%2==0 else -.35) if i<6 else (.15,.08,.12)[i-6]
    mu=np.zeros((1,6))
    if i in (2,3,4,5):
        use=[j for j in range(3) if i>=4 or j!=rep%3]
        v=np.array(list(product((-1,1),repeat=len(use))))*np.sqrt((.45 if i<4 else .35)/(N-1))
        mu=np.zeros((len(v),6))
        for r,j in enumerate(use):
            a,b=COMPLEMENTS[j]
            mu[:,a]=v[:,r]
            mu[:,b]=-np.sign(t)*v[:,r]
    if i==6:
        drift=np.array(list(product((-1,1),repeat=5)))*.02
        mu=np.tile([0,0,.42,0,.08,0.],(len(drift),1))
        mu[:,:5]+=drift
    law=(1+mu@PHI.T+t*F)/8
    assert law.min()>0
    np.testing.assert_allclose(law.sum(axis=1),1.,atol=1e-14)
    if i in (4,5):
        d=(PHI.T*law.mean(axis=0))@PHI+(N-1)*mu.T@mu/len(mu)
        np.testing.assert_allclose(d,1.35*np.eye(6),atol=1e-13)
    return law


def score(g,prob):
    return float(np.sum(np.maximum(0,g)-g*prob)/4)


def integrate(mean,t):
    # A plug-in buys for K > B(1-base)/2, where K positives out of B.
    # The scaled gain is a multiple of 1/(10*N*B). Resolve exact ties by
    # integer arithmetic in the numerator of the count cutoff.
    base=net(0.,mean,PRICE)
    mult=10*N*B
    scaled=np.rint(mult*base).astype(np.int64)
    assert np.max(abs(mult*base-scaled))<1e-6
    cutoff=(B*(mult-scaled))//(2*mult)
    return bdtrc(np.clip(cutoff,0,B-1),B,(1+t)/2)*(cutoff<B)+(cutoff<0)*(1-bdtrc(0,B,(1+t)/2))


def trial(i,rep):
    rng=np.random.default_rng([SEED,i,rep])
    laws=mixture(i,rep,rng)
    avg=laws.mean(axis=0)
    mu=avg@PHI
    t=float(avg@F)
    g=net(t,mu,PRICE)
    # A fresh profile, integrated exactly under the average market law.
    assert np.isclose((np.maximum(0,g).sum()/4),
                      sum(max(0.,float(avg[(PHI[:,0]==x)&(PHI[:,1]==y)]@
                                  (F[(PHI[:,0]==x)&(PHI[:,1]==y)]-PRICE)))
                          for x,y in product((-1,1),repeat=2)))
    kinds=rng.integers(len(laws),size=B)
    counts=rng.multinomial(N,laws[kinds])@PHI
    sample=2*rng.binomial(B,(1+t)/2)/B-1
    # Only old feature sums reach the planner.
    mean,lo,hi,tlo,thi=aggregate(counts,N)
    certified=build(mean,lo,hi,tlo,thi,PRICE,B)
    empirical_t,radius=common_model(counts,N)
    diagonal=build(mean,lo,hi,max(-1,empirical_t-radius),min(1,empirical_t+radius),PRICE,B)
    plug=net(empirical_t,mean,PRICE)>1e-13
    standard=net(max_entropy(mean),mean,PRICE)>1e-13
    popular=np.sign(CONTRAST[:,2]*mean[2])>0
    audit=net(sample,mean,PRICE)>1e-13
    integrated=integrate(mean,t)
    strong=(certified.lower>=0)|(certified.upper<=0)
    covered=bool(np.all(lo<=mu)&np.all(mu<=hi)&(tlo<=t<=thi)&
                 np.all(certified.lower<=g)&np.all(g<=certified.upper))
    wrong=((certified.lower>=0)&(g< -1e-13))|((certified.upper<=0)&(g>1e-13))
    if covered:
        assert not np.any(wrong)
    common=dict(scenario=NAMES[i], replicate=rep,coverage=covered,
                certified_cells=int(strong.sum()),false_cells=int(wrong.sum()),
                theta=t,theta_lo=tlo,theta_hi=thi,trigger=certified.threshold,
                diagonal_trigger=diagonal.threshold,default=score(g,0.),
                popular=score(g,popular),maxent=score(g,standard),plug=score(g,plug),
                never=score(g,certified.probability),audit_raw=score(g,audit),
                always_mean=score(g,integrated))
    def outcome(policy,fee):
        if not policy.choose(fee):
            return score(g,policy.probability),score(g,policy.probability)
        realized=policy.execute(fee,sample)
        expected=np.where(policy.cells_to_update,integrated,policy.probability)
        return score(g,realized)+fee,score(g,expected)+fee
    for fee in FEES:
        cost,expected=outcome(certified,fee)
        diag,diag_exp=outcome(diagonal,fee)
        assert not covered or expected<=certified.forecast(fee)+1e-10
        yield dict(**common,fee=fee,buy=certified.choose(fee),diagonal_buy=diagonal.choose(fee),
                   certified=cost,certified_expected=expected,forecast=certified.forecast(fee),
                   forecast_holds=expected<=certified.forecast(fee)+1e-10,
                   diagonal=diag,diagonal_expected=diag_exp,always=common["audit_raw"]+fee)


def write(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:int(v) if isinstance(v,(bool,np.bool_))
                             else f"{v:.11g}" if isinstance(v,float) else v
                             for k,v in row.items()})


def summarize(rows):
    def series(col):
        return np.array([float(x[col]) for x in rows])
    def se(x):
        return float(x.std(ddof=1)/np.sqrt(len(x)))
    out=dict(scenario=rows[0]['scenario'],fee=rows[0]['fee'],archives=len(rows),
             n=N,markets=B,coverage=series('coverage').mean(),
             decided=series('certified_cells').mean()/4,
             false=series('false_cells').mean()/4,
             mean_width=(series('theta_hi')-series('theta_lo')).mean(),
             buys=series('buy').mean(),diagonal_buys=series('diagonal_buy').mean(),
             forecast=series("forecast").mean(),forecast_coverage=series("forecast_holds").mean(),
             risk_integrated=series("certified_expected").mean())
    for name in METHODS:
        vals=series(name)
        diff=vals-series("certified")
        out[name]=vals.mean()
        out[name+"_se"]=se(vals)
        if name!="certified":
            out[name+"_minus_cert"]=diff.mean()
            out[name+"_diff_se"]=se(diff)
    return out


if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--out",type=Path,default=Path("."))
    cli.add_argument("--repeats",type=int,default=256)
    cli.add_argument("--details",action="store_true")
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    summary=[]
    for i,name in enumerate(NAMES):
        rows=[x for rep in range(args.repeats) for x in trial(i,rep)]
        if args.details:
            write(args.out/(name+".csv"),rows)
        for fee in FEES:
            summary.append(summarize([r for r in rows if r['fee']==fee]))
        print("completed",name,flush=True)
    write(args.out/"results.csv",summary)
