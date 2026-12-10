"""Two reached impressions, two viewers, the same two videos and fixed exposure counts."""

import argparse
import json

import numpy as np

from kuairand_data import RANDOM, RESULTS, Environment, read_events
from paired_results import add_decisions, band, write_rows
from ranking_study import COHORTS, FROZEN, MAX_GAP, choose, feature_table, run_models
from scipy.special import expit


def match(log, start, env):
    """Choose opportunities from past information before seeing the two target IDs."""
    _, first, counts = np.unique(log.u,return_index=True,return_counts=True)
    positions = []
    for begin, count in zip(first,counts):
        # Restrict by ten past tab-1 insertions so release admission is already guaranteed.
        ix = np.arange(begin+10,begin+count)
        elapsed = log.time[ix]-log.time[ix-1]
        keep = (log.date[ix]>=start) & (elapsed>0) & (elapsed<=MAX_GAP)
        if keep.any():
            positions.append(ix[keep][0])
    pos = np.array(positions, dtype=int)
    pos = pos[np.lexsort((log.u[pos],log.time[pos]))]
    block = log.time[pos]//600000
    left, right = [], []
    for key in np.unique(block):
        indices = pos[block==key]
        n = len(indices)//2*2
        left.extend(indices[:n:2])
        right.extend(indices[1:n:2])
    p, q = np.asarray(left), np.asarray(right)
    a1,a2,b,c = log[p-1],log[q-1],log[p],log[q]
    keep = b.v != c.v
    # These restrictions depend on the unordered pair of video IDs.
    for person in (a1,a2):
        for video in (b.v,c.v):
            keep &= person.v != video
            keep &= ~np.asarray(env.seen[person.u,video]).ravel()
    return (a1[keep],a2[keep],b[keep],c[keep],
            dict(reached=len(pos),matched=len(p),eligible=int(keep.sum())))


def score(env, fits, settings, a, b, c):
    x, info = feature_table(env,(a,b,c))
    _,scores = run_models(x,info,fits)
    out = {}
    for name,value in scores.items():
        out[name+"_b"],out[name+"_c"] = np.split(value,2)
    return add_decisions(out,settings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("develop","test"))
    args = parser.parse_args()
    env = Environment()
    fits = json.loads(FROZEN.read_text())
    settings = json.loads((RESULTS.parent/"decision-settings.json").read_text())["chosen"]
    comparisons = (("audience","appeal"),("profile","audience"),("compact","state"),
                   ("one_sided","compact"),("always","pair_prior"),("forced_always","pair_prior"),
                   ("forced_agreement","pair_prior"))
    rows = []
    for cohort in (("validation",) if args.phase=="develop" else ("confirmation","replication")):
        groups,start,end = COHORTS[cohort]
        log = read_events(RANDOM,groups,20220422,end)
        a1,a2,b,c,scope = match(log,start,env)
        # Slot 1 actually received B, slot 2 actually received C.
        s1,s2 = score(env,fits,settings,a1,b,c),score(env,fits,settings,a2,b,c)
        def assignment(model):
            original = s1[model+"_b"]+s2[model+"_c"]
            swap = s1[model+"_c"]+s2[model+"_b"]
            return choose(original,swap)
        # This center is symmetric in assignment and uses no test outcome.
        center = sum(expit(s[m]) for s in (s1,s2) for m in ("compact_b","compact_c"))/4
        observed = (b.y+c.y)/2
        balance = np.mean((b.v<c.v) == (a1.u<a2.u))
        for model,base in comparisons:
            p0,p1 = assignment(base),assignment(model)
            gain = 2*(p1-p0)*(observed-center)
            mean,lo,hi = np.array(band(gain,np.arange(len(b))))*1000
            rows.append(dict(cohort=cohort,model=model,base=base,**scope,
                             balance=balance,gap_seconds_median=np.median(c.time-b.time)/1000,
                             matched_observed_long=float(observed.mean()),
                             switches=int(np.sum(p1!=p0)), factual_fraction=p1.mean(),
                             gain_per_1000=mean,lo=lo,hi=hi,
                             uncentered_gain=1000*np.mean(2*(p1-p0)*observed)))
    write_rows(args.phase+"-allocation.csv",rows)


if __name__=="__main__":
    main()
