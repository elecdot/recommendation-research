"""Transfer the frozen 256-candidate rankings to the complete unseen catalog."""

import argparse
import json
import os

import numpy as np
from scipy import sparse
import torch

from data import ART,CORPORA,FROZEN,SEEDS,check_frozen,labels_at,role_users
from deployment import Portable,vectors
from nominate import digest,fingerprint
from ranking import Backbone,DISCOUNTS
from retrieval import top_ids
from train import model_dir


def score(query,item,users,seen,labels,device,all_counts=None):
    q=[torch.as_tensor(v[users],dtype=torch.float64,device=device) for v in query]
    i=[torch.as_tensor(v,dtype=torch.float64,device=device) for v in item]
    ranks=[]
    for start in range(0,len(users),48):
        ids=users[start:start+48]
        s=sum(left[start:start+48]@right.T for left,right in zip(q,i))
        r,c=seen[ids].nonzero()
        s[r,c]=-torch.inf
        ranks.append(top_ids(s.cpu().numpy(),10))
    top=np.vstack(ranks)
    hits=labels_at(labels,users,top)
    count=labels[users].getnnz(axis=1) if all_counts is None else all_counts[users]
    return (hits@DISCOUNTS)/np.cumsum(DISCOUNTS)[np.minimum(count,10)-1],hits.sum(axis=1)/count


def run(name,depth,seed,rate,device):
    folder=model_dir(name,depth,seed)
    path=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
    check_frozen(path)
    dest=folder/f"catalog-{rate}.npz"
    meta=folder/f"catalog-{rate}.json"
    if meta.exists() and json.loads(meta.read_text())["freeze"]==digest(path): return
    rec=json.loads(path.read_text())
    labels=sparse.load_npz(ART/name/"test.npz")
    seen=sparse.load_npz(ART/name/"fit.npz")+sparse.load_npz(ART/name/"val.npz")
    users=role_users(name,"test",labels,1024)
    data={"users":users}; mapping={}; sizes={}
    for role in ("pool","layer","one","pool-cap","layer-cap"):
        key=rec["methods"][rec["primary"][role]]["hash"]
        mapping[role]=key
        if key+"__ndcg" in data: continue
        obj=Portable.load(folder/"packets"/(key+".npz"))
        assert fingerprint(obj)==key
        query,item=vectors(obj.layout,obj.queries,obj.rows,obj.book)
        data[key+"__ndcg"],data[key+"__recall"]=score(query,item,users,seen,labels,device)
        # Count is a uint16, so each self-contained chunk repeats its query
        # and any codebook. The candidate union is ranked before selecting ten.
        chunks=[np.arange(j,min(j+65535,seen.shape[1]),dtype=np.uint32)
                for j in range(0,seen.shape[1],65535)]
        sizes[key]=sum(len(obj.block(int(users[0]),ids)) for ids in chunks)
    model=Backbone(name,depth,seed)
    data["float__ndcg"],data["float__recall"]=score([model.up],[model.ip],users,seen,labels,device)
    tmp=dest.with_suffix(".pending.npz")
    np.savez_compressed(tmp,**data)
    os.replace(tmp,dest)
    meta.write_text(json.dumps(dict(freeze=digest(path),roles=mapping,bytes=sizes,users=len(users),
                                     chunks=(seen.shape[1]+65534)//65535),indent=2)+"\n")
    print(name,depth,seed,rate,"catalog",len(users),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets",nargs="+",choices=CORPORA)
    parser.add_argument("--device",choices=("cpu","cuda"),default="cuda")
    parser.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS))
    args=parser.parse_args()
    torch.set_num_threads(2)
    for name in args.datasets:
        for depth in (1,3):
            for seed in args.seeds:
                for rate in (24,48): run(name,depth,seed,rate,args.device)
