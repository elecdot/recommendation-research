"""Paired, simultaneous user-level inference conditional on the fitted seeds."""

import argparse
from collections import defaultdict
from hashlib import file_digest
import json

import numpy as np

from data import ART,CORPORA,FROZEN,SEEDS,model_dir
from records import RESULTS,csv_file


EXTERNAL=("yelp2018","amazon-book")
MARGIN=0.0015


def file_sha(path):
    with path.open("rb") as f: return file_digest(f,"sha256").hexdigest()


def bounds(cells,draws=4999):
    """Paired multiplier bootstrap, retaining common users across rates and depths."""
    rng=np.random.default_rng(882101)
    maxima=np.zeros((draws,2),dtype=float)
    groups=defaultdict(list)
    for key in cells: groups[key[0]].append(key)
    basic={}
    for name,keys in groups.items():
        x=np.column_stack([cells[k] for k in keys]).astype(float)
        n=len(x); mean=x.mean(axis=0)
        centered=x-mean
        norm=np.linalg.norm(centered,axis=0)
        se=norm/np.sqrt(n*(n-1))
        z=centered/np.maximum(norm,1e-15)
        for start in range(0,draws,80):
            m=min(80,draws-start)
            signs=rng.integers(0,2,size=(m,n),dtype=np.int8).astype(float)*2-1
            t=signs@z
            maxima[start:start+m,0]=np.maximum(maxima[start:start+m,0],np.max(abs(t),axis=1))
            maxima[start:start+m,1]=np.maximum(maxima[start:start+m,1],np.max(-t,axis=1))
        for j,k in enumerate(keys): basic[k]=(mean[j],se[j],n)
    c2,c1=np.quantile(maxima,.95,axis=0,method="higher")
    return {k:dict(delta=float(x),se=float(s),users=n,lower=float(x-c2*s),upper=float(x+c2*s),
                   upper_one_sided=float(x+c1*s),critical_two=float(c2),critical_upper=float(c1))
            for k,(x,s,n) in basic.items()}


def summarize(size,part,corpora):
    pipeline, challengers, alternatives, strata={}, {}, {}, {}
    tables, ranges, subgroup_details=[],{},{}
    for name in corpora:
        common_roster=None
        candidate_hash=file_sha(ART/name/f"candidates-{part}.npz")
        label_hash=file_sha(ART/name/("test.npz" if part=="test" else "val.npz"))
        for depth in (1,3):
            for rate in (24,48):
                byrole=defaultdict(list); arrays=defaultdict(list); degree=None; contrast_groups=[]
                exposure,rolemem=[],defaultdict(list)
                for seed in SEEDS:
                    folder=model_dir(name,depth,seed)
                    proof=json.loads((folder/f"score-{part}-{size}-{rate}.json").read_text())
                    scored=folder/f"score-{part}-{size}-{rate}.npz"
                    assert proof["outputs_sha256"]==file_sha(scored) and proof["candidate_file"]==candidate_hash
                    assert proof["labels_file"]==label_hash
                    manifest=(FROZEN if part=="test" else folder/"preview")/f"{name}-L{depth}-s{seed}-{rate}.json"
                    assert proof["manifest"]==file_sha(manifest)
                    with np.load(scored) as z:
                        if common_roster is None: common_roster=z["users"]
                        else: np.testing.assert_array_equal(z["users"],common_roster)
                        if degree is None:
                            degree=z["groups"]; baseusers=z["users"]
                        else:
                            np.testing.assert_array_equal(z["users"],baseusers)
                        contrast_groups.append(z["contrast_group"])
                        exposure.append(np.mean(z["covered"]/z["positives"]))
                        mapping=dict(proof["roles"],cloud="cloud",float="float")
                        for role,h in mapping.items():
                            for metric in ("ndcg","recall","hits","overlap"):
                                byrole[(role,metric)].append(z[h+"__"+metric])
                            if h in proof["payloads"]:
                                rolemem[role].append(proof["payloads"][h]["bytes"])
                        for tag,h in proof["methods"].items():
                            if h+"__ndcg" in z.files:
                                arrays[tag].append(z[h+"__ndcg"]-z[proof["roles"]["pool"]+"__ndcg"])
                key=name,depth,rate
                avg={k:np.mean(np.stack(v).astype(float),axis=0) for k,v in byrole.items()}
                for role in mapping:
                    tables.append(dict(dataset=name,depth=depth,rate=rate,role=role,users=len(baseusers),
                                       ndcg=float(avg[role,"ndcg"].mean()),recall=float(avg[role,"recall"].mean()),
                                       hits_per_seed=float(avg[role,"hits"].sum()),
                                       overlap=float(avg[role,"overlap"].mean()),coverage=float(np.mean(exposure)),
                                       min_bytes=min(rolemem[role],default=""),max_bytes=max(rolemem[role],default="")))
                diff=avg["layer","ndcg"]-avg["pool","ndcg"]
                pipeline[key]=diff
                effects=[(a-b).mean() for a,b in zip(byrole["layer","ndcg"],byrole["pool","ndcg"])]
                ranges[key]=(min(effects),max(effects))
                for role,rival in (("layer","one"),("layer","pool-one"),("layer-cap","pool-cap"),("layer-cap","one-cap")):
                    alternatives[(*key,role+"-vs-"+rival)]=avg[role,"ndcg"]-avg[rival,"ndcg"]
                for tag,vals in arrays.items():
                    if len(vals)!=len(SEEDS): continue
                    if tag in ("ptq-layer","ptq-parity","ptq-contrast","four","fourqat","route-route","route-detail","exposure") or tag.startswith("qat-layer-"):
                        challengers[(*key,tag)]=np.mean(np.stack(vals).astype(float),axis=0)
                for grouping,assignments in (("degree",[degree]*len(SEEDS)),("contrast",contrast_groups)):
                    for g in range(3):
                        # Use influence functions over the common entire cohort so
                        # correlated subgroup and depth comparisons can be bootstrapped jointly.
                        contributions=[]; counts=[]
                        for bins,layer,pool in zip(assignments,byrole["layer","ndcg"],byrole["pool","ndcg"]):
                            mask=(bins==g);effect=layer.astype(float)-pool
                            mean=effect[mask].mean()
                            contributions.append(np.where(mask,(effect-mean)/mask.mean(),0)+mean)
                            counts.append(int(mask.sum()))
                        sk=(*key,grouping,g)
                        strata[sk]=np.mean(contributions,axis=0)
                        subgroup_details[sk]=(min(counts),max(counts))
    prefix="external" if tuple(corpora)==EXTERNAL else "development"
    csv_file(RESULTS/f"{prefix}-{size}-quality.csv",tables)
    for tag,cells in (("paired",pipeline),("alternatives",alternatives),("menu",challengers),("strata",strata)):
        if not cells: continue
        estimates=bounds(cells)
        rows=[]
        for key,v in estimates.items():
            row=dict(dataset=key[0],depth=key[1],rate=key[2])
            if len(key)>3: row["contrast"]=key[3]
            if len(key)>4: row.update(group=key[4],group_users_min=subgroup_details[key][0],group_users_max=subgroup_details[key][1])
            row.update(v)
            if tag=="paired":
                row.update(seed_min=ranges[key][0],seed_max=ranges[key][1],
                           excludes_margin=(v["upper_one_sided"]<MARGIN))
            rows.append(row)
        csv_file(RESULTS/f"{prefix}-{size}-{tag}.csv",rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sizes",nargs="+",type=int,default=[256,1024])
    p.add_argument("--domain",choices=("external","development"),default="external")
    args=p.parse_args()
    for size in args.sizes:
        summarize(size,"test",EXTERNAL if args.domain=="external" else CORPORA[:2])
