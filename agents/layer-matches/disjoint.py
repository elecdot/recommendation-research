"""A second confirmation cohort drawn from users whose validation targets were never used."""

import argparse
import json

import numpy as np
from scipy import sparse

from data import ART,FROZEN,SEEDS,check_frozen,labels_at,model_dir
from deployment import Portable
from inference import EXTERNAL,bounds
from nominate import fingerprint,physical_scores
from ranking import DISCOUNTS,View
from records import RESULTS,csv_file
from retrieval import top_ids


def inventory(name,size=256):
    folder=ART/name
    roles=np.load(folder/"roles.npy")
    target=sparse.load_npz(folder/"test.npz")
    ids=np.flatnonzero(np.isin(roles,[1,2,3,4])&(target.getnnz(axis=1)>0))
    used=[]
    for part in ("cal","select","test"):
        with np.load(folder/f"candidates-{part}.npz") as f:used.extend(f["users"].tolist())
    ids=ids[~np.isin(ids,used)]
    np.random.default_rng(1041).shuffle(ids)
    seen=sparse.load_npz(folder/"fit.npz")+sparse.load_npz(folder/"val.npz")
    with np.load(folder/"cloud.npz") as z:u,i=z["user"],z["item"]
    ranks=[]
    for start in range(0,len(ids),96):
        batch=ids[start:start+96]
        scores=u[batch]@i.T;r,c=seen[batch].nonzero();scores[r,c]=-np.inf
        ranks.append(top_ids(scores,size))
    rank=np.vstack(ranks)
    dest=folder/("candidates-disjoint.npz" if size==256 else f"candidates-disjoint-{size}.npz")
    if size>256:
        with np.load(folder/"candidates-disjoint.npz") as original:
            np.testing.assert_array_equal(ids,original["users"])
            np.testing.assert_array_equal(rank[:,:256],original["rank"])
    np.savez(dest,users=ids.astype(np.int32),rank=rank)
    print(name,"additional disjoint cohort",len(ids),size,flush=True)


def run(name,depth,seed):
    folder=ART/name;loc=model_dir(name,depth,seed)
    with np.load(folder/"candidates-disjoint.npz") as z:ids=z["users"];items=np.sort(z["rank"],axis=1)
    view=object.__new__(View);view.users=ids;view.ids=items
    truth=sparse.load_npz(folder/"test.npz")
    view.truth=labels_at(truth,ids,items);view.counts=truth[ids].getnnz(axis=1)
    view.inv_ideal=1/np.cumsum(DISCOUNTS)[view.counts.clip(1,10)-1]
    for rate in (24,48):
        seal=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json";check_frozen(seal)
        rec=json.loads(seal.read_text());result={"users":ids};seen={}
        for family in ("layer","pool","one"):
            method=rec["methods"][rec["primary"][family]];h=method["hash"]
            if h not in seen:
                obj=Portable.load(loc/"packets"/(h+".npz"));assert fingerprint(obj)==h
                assert len(obj.block(ids[0],items[0]))==16+256+256*(4+rate)
                seen[h]=view.metrics(physical_scores(obj,view))
            for k in ("ndcg","recall"):result[family+"_"+k]=seen[h][k]
        np.savez_compressed(loc/f"disjoint-{rate}.npz",**result)
    print(name,depth,seed,"disjoint scores",flush=True)


def analyze():
    extra={};combined={};rows=[]
    for name in EXTERNAL:
        for d in (1,3):
            for rate in (24,48):
                ed=[];both=[];measures=[]
                for seed in SEEDS:
                    loc=model_dir(name,d,seed)
                    proof=json.loads((loc/f"score-test-256-{rate}.json").read_text())
                    with np.load(loc/f"score-test-256-{rate}.npz") as main,np.load(loc/f"disjoint-{rate}.npz") as new:
                        assert not np.intersect1d(main["users"],new["users"]).size
                        secondary=new["layer_ndcg"].astype(float)-new["pool_ndcg"]
                        primary=main[proof["roles"]["layer"]+"__ndcg"].astype(float)-main[proof["roles"]["pool"]+"__ndcg"]
                        ed.append(secondary);both.append(np.r_[primary,secondary])
                        measures.append([new[f+"_ndcg"].mean() for f in ("layer","pool","one")])
                key=name,d,rate;extra[key]=np.mean(ed,axis=0);combined[key]=np.mean(both,axis=0)
                means=np.mean(measures,axis=0)
                rows.append(dict(dataset=name,depth=d,rate=rate,additional_users=len(extra[key]),layer=means[0],pool=means[1],one=means[2]))
    csv_file(RESULTS/"disjoint-quality.csv",rows)
    for tag,data in (("disjoint",extra),("combined",combined)):
        csv_file(RESULTS/f"{tag}-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],**v) for k,v in bounds(data).items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("inventories","evaluate","analyze"));p.add_argument("--datasets",nargs="+",choices=EXTERNAL,default=list(EXTERNAL))
    p.add_argument("--size",choices=(256,1024),type=int,default=256)
    a=p.parse_args()
    if a.phase=="analyze":analyze()
    else:
        for n in a.datasets:
            if a.phase=="inventories":inventory(n,a.size)
            else:
                for d in (1,3):
                    for s in SEEDS:run(n,d,s)
