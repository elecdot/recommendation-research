"""Review check: learn all shared profile normalization on the pre-period donors only."""

import numpy as np

from kuairand_data import RANDOM, Environment, read_events
from paired_results import FAMILY, paired, write_rows
from ranking_study import COHORTS, episodes, feature_table, run_models


def evaluate(env, cohort, fits=None):
    g,start,end=COHORTS[cohort]
    table, info=feature_table(env,episodes(env,read_events(RANDOM,g,start,end)))
    fits,scores=run_models(table,info,fits)
    for name,s in scores.items():
        info[name+"_b"],info[name+"_c"]=np.split(s,2)
    return fits,info


def main():
    env=Environment(donor_only_profile_reference=True)
    fits,_=evaluate(env,"fit")
    _,one=evaluate(env,"confirmation",fits)
    _,two=evaluate(env,"replication",fits)
    both={k:np.r_[one[k],two[k]] for k in one}
    rows=[]
    for label,z in (("confirmation",one),("replication",two),("pooled",both)):
        for model,base in (("audience","content"),("state","profile"),("compact","state"),
                           ("always","pair_prior"),("agreement","pair_prior"),("always","compact")):
            rows.append(dict(cohort=label,model=model,base=base,
                             **paired(z,model,base,FAMILY,exact=True)))
    write_rows("donor-only-normalization.csv",rows)


if __name__=="__main__":
    main()
