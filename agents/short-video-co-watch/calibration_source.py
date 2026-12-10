"""Post-review sensitivity to the availability of early randomized calibration labels."""

import numpy as np

from kuairand_data import (N_ITEMS, RANDOM, STANDARD, Environment, rate, read_events, totals)
from paired_results import average, band, metrics, upper_bounded, write_rows
from ranking_study import COHORTS, episodes, feature_table, run_models


def sampled_training(left,right):
    """Equal numbers of triples per (viewer, B date) using no outcome values."""
    def groups(ep):
        out={}
        for i,(u,day) in enumerate(zip(ep[1].u,ep[1].date)):
            out.setdefault((u,day),[]).append(i)
        return out
    lg,rg=groups(left),groups(right)
    a,b=[],[]
    rng=np.random.default_rng(20261229)
    for key in sorted(lg.keys()&rg.keys()):
        n=min(len(lg[key]),len(rg[key]))
        a.extend(rng.choice(lg[key],n,replace=False))
        b.extend(rng.choice(rg[key],n,replace=False))
    return tuple(x[np.sort(a)] for x in left),tuple(x[np.sort(b)] for x in right)


def probabilities(env,source):
    r=read_events(source,range(4),20220422,20220426)
    n,y=totals(r.v,r.y,N_ITEMS)
    tag=env.catalog.tag
    tn,ty=totals(tag[r.v],r.y,int(tag.max())+1)
    return rate(n,y,rate(tn,ty,r.y.mean(),35)[tag],15)


def main():
    env=Environment()
    g,start,end=COHORTS["fit"]
    random=episodes(env,read_events(RANDOM,g,start,end))
    standard=episodes(env,read_events(STANDARD,g,start,end))
    mrand,mstd=sampled_training(random,standard)
    g1,lo,hi=COHORTS["confirmation"]
    g2=COHORTS["replication"][0]
    test=episodes(env,read_events(RANDOM,g1+g2,lo,hi))
    rows=[]
    values={}
    for prior_name,source in (("random",RANDOM),("ordinary",STANDARD)):
        env.random_rate=probabilities(env,source)
        xt,info=feature_table(env,test)
        for train_name,ep in (("random",random),("ordinary",standard),
                              ("matched_random",mrand),("matched_ordinary",mstd)):
            x,train_info=feature_table(env,ep)
            fits,_=run_models(x,train_info)
            _,scores=run_models(xt,info,fits)
            z=dict(info)
            for name,s in scores.items():
                z[name+"_b"],z[name+"_c"]=np.split(s,2)
            u=z["u"]
            for model,base in (("appeal","coin"),("audience","content"),("compact","state"),
                               ("always","pair_prior"),("always","compact")):
                _,val,loss=metrics(z,model)
                _,ref,_=metrics(z,base)
                value,low,high=np.array(band(val-ref,u))*1000
                if model in ("audience","compact"):
                    values[prior_name,train_name,model]=average(val,u)
                rows.append(dict(prior_source=prior_name,training=train_name,
                                 fitting_users=len(np.unique(train_info["u"])),
                                 fitting_choices=len(train_info["u"]),model=model,base=base,
                                 test_users=len(np.unique(u)),test_choices=len(u),
                                 chosen_per_1000=1000*average(val,u).mean(),
                                 logloss=average(loss,u).mean(),gain_per_1000=value,lo=low,hi=high))
    write_rows("calibration-source.csv",rows)
    direct=[]
    pairs=((("random","random"),("ordinary","ordinary")),
           (("random","random"),("random","ordinary")),
           (("random","ordinary"),("ordinary","ordinary")),
           (("random","matched_random"),("random","matched_ordinary")),
           (("ordinary","matched_random"),("ordinary","matched_ordinary")))
    for model in ("audience","compact"):
        for treatment,control in pairs:
            x=values[treatment[0],treatment[1],model] - values[control[0],control[1],model]
            point,lo,hi=np.array(band(x,np.arange(len(x))))*1000
            # Ten post-review paired contrasts. Condition on this fixed model family.
            alpha=.025/(len(pairs)*2)
            direct.append(dict(model=model,prior=treatment[0],fit=treatment[1],
                               reference_prior=control[0],reference_fit=control[1],users=len(x),
                               gain_per_1000=point,lo=lo,hi=hi,
                               bounded_lo=-1000*upper_bounded(-x,alpha),
                               bounded_hi=1000*upper_bounded(x,alpha)))
    write_rows("calibration-direct.csv",direct)


if __name__=="__main__":
    main()
