"""Post-confirmation diagnostics for opportunity coverage and planted decision scale."""

import numpy as np
from scipy.special import expit

from paired_results import average, equal_viewer_weights, matched_pairs, read, write_rows
from ranking_study import choose


def main():
    coverage, planted = [], []
    for ci, cohort in enumerate(("confirmation","replication")):
        rr=read(cohort,"RR")
        for anchor,z in zip(("random","ordinary"),matched_pairs(rr,read(cohort,"SR"))):
            u=z["u"]
            signals={"historical_joint_exposure": np.maximum(z["b_n"],z["c_n"])>0,
                     "nonzero_pair_slope": (z["b_r"]!=0)|(z["c_r"]!=0),
                     "stable_sign": z["b_stable"]|z["c_stable"],
                     "anchor_long": z["anchor_y"]}
            line={k:average(v,u).mean() for k,v in signals.items()}
            coverage.append(dict(cohort=cohort,anchor=anchor,users=len(np.unique(u)),choices=len(u),
                                 median_ab_hours=np.median((z["b_time"]-z["a_time"])/3600000),**line))
        for source,z in (("RR",rr),("challenge",read(cohort,"challenge"))):
            u=z["u"]
            w=equal_viewer_weights(u)
            w/=w.sum()
            bs,cs=z["pair_prior_b"],z["pair_prior_c"]
            ref=choose(bs,cs)
            for gamma in (8,32):
                sb=bs+gamma/8*(z["forced_always_b"]-bs)
                sc=cs+gamma/8*(z["forced_always_c"]-cs)
                d=choose(sb,sc)-ref
                m=d!=0
                pb,pc=expit(sb[m]),expit(sc[m])
                weights=w[m]*d[m]*1000
                expected=np.dot(weights,pb-pc)
                rng=np.random.default_rng(20261220+ci)
                simulated=[]
                for _ in range(20):
                    by=rng.binomial(1,pb,size=(25,len(pb)))
                    cy=rng.binomial(1,pc,size=(25,len(pc)))
                    simulated.extend((by-cy) @ weights)
                planted.append(dict(cohort=cohort,source=source,slope=gamma,draws=500,
                                    oracle_rank_gain=expected,mc_mean=np.mean(simulated),
                                    mc_q025=np.quantile(simulated,.025),mc_q975=np.quantile(simulated,.975),
                                    positive_draw_fraction=np.mean(np.array(simulated)>0)))
    write_rows("shared-target-coverage.csv",coverage)
    write_rows("planted-scale.csv",planted)


if __name__=="__main__":
    main()
