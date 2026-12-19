"""Post-protocol comparison on the same seeds. Never overwrite results.csv."""
from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from frontier import plan
from policy import F, PHI, build, common_model, aggregate, net
from simulate import mixture, score, integrate, SEED, B, N, NAMES, PRICE, FEES, write


def trial(i,rep):
    # Use exactly the same generated rows as the fixed plan.
    rng=np.random.default_rng([SEED,i,rep])
    laws=mixture(i,rep,rng)
    mean_law=laws.mean(axis=0)
    mu=mean_law@PHI
    t=mean_law@F
    gain=net(t,mu,PRICE)
    obs=rng.multinomial(N,laws[rng.integers(len(laws),size=B)])@PHI
    new=plan(obs,N,PRICE,B)
    average,lo,hi,tlo,thi=aggregate(obs,N)
    frozen=build(average,lo,hi,tlo,thi,PRICE,B)
    # At a capped radius of one reset the center as in adaptive.tex.
    # This sensitivity variant only modifies the diagonal comparator.
    diagonal,rad=common_model(obs,N)
    diagonal=0. if rad>=1 else diagonal
    alt=build(average,lo,hi,max(-1,diagonal-rad),min(1,diagonal+rad),PRICE,B)
    audited=integrate(average,t)
    old=score(gain,new.probability)
    fresh=score(gain,np.where(new.risk>new.after,audited,new.probability))
    # Gain coverage alone does not control the plug-in term after purchase.
    gains_covered=bool(np.all((gain>=new.lower-1e-12)&(gain<=new.upper+1e-12)))
    covers=new.covers_moments(mu,t)
    resolved=(new.lower>=0)|(new.upper<=0)
    wrong=((new.lower>0)&(gain< -1e-12))|((new.upper<0)&(gain>1e-12))
    if gains_covered:
        assert not wrong.any()
    if covers:
        assert gains_covered and np.all(np.abs(new.base-(gain-t))<=new.radius+1e-11)
    for fee in FEES:
        def expected(a):
            if a.choose(fee):
                return fee+score(gain,np.where(a.cells_to_update,audited,a.probability))
            return score(gain,a.probability)
        reference=expected(frozen)
        recoded=expected(alt)
        for cap in (0.,.5,1.):
            pr=new.purchase_probability(fee,cap)
            loss=old+pr*(fee+fresh-old)
            forecast=new.upper_regret(fee,cap)
            if covers:
                assert loss<=forecast+1e-9
            yield dict(scenario=NAMES[i],rep=rep,fee=fee,cap=cap,buys=pr,
                       decided=float(resolved.mean()),wrong=float(wrong.mean()),
                       gain_coverage=int(gains_covered),moment_coverage=int(covers),forecast=forecast,
                       forecast_holds=int(loss<=forecast+1e-9),expected_loss=loss,
                       frozen_loss=reference,delta=loss-reference,
                       alt_diag=recoded,alt_diag_buy=int(alt.choose(fee)))


def collect(rows,ref):
    for fee in FEES:
        for cap in (0.,.5,1.):
            subset=[r for r in rows if r["fee"]==fee and r["cap"]==cap]
            head=dict(scenario=subset[0]["scenario"],fee=fee,cap=cap,archives=len(subset))
            for col in list(subset[0])[4:]:
                vals=np.array([r[col] for r in subset])
                head[col]=float(vals.mean())
                head[col+"_se"]=float(vals.std(ddof=1)/np.sqrt(len(subset)))
            if len(subset)==256:
                assert abs(head["frozen_loss"]-ref[head["scenario"],fee])<1e-10
            yield head


if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--out",type=Path,default=Path("comparison.csv"))
    cli.add_argument("--repeats",type=int,default=256)
    opt=cli.parse_args()
    with Path(__file__).with_name("results.csv").open() as f:
        ref={(row["scenario"],float(row["fee"])):float(row["risk_integrated"]) for row in csv.DictReader(f)}
    summary=[]
    for i,name in enumerate(NAMES):
        result=[x for rep in range(opt.repeats) for x in trial(i,rep)]
        summary.extend(collect(result,ref))
        print("paired",name,flush=True)
    write(opt.out,summary)
