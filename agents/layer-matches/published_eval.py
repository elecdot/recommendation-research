"""Seal and evaluate the published-model sensitivity at equal query and item row bytes."""

import argparse
import json
import os

import numpy as np

import nativecode
from compact_profile import compress,scoring
from data import CORPORA,FROZEN,check_frozen,model_dir
from deployment import Portable
from nominate import digest,fingerprint
from ranking import Backbone,View


def run(name,depth,dim,seed,phase):
    rate=(depth+1)*(4+dim//8)
    if rate not in (24,48):raise ValueError("unmatched author width")
    folder=model_dir(name,depth,seed,dim)
    trained=json.loads((folder/"published.json").read_text())
    seal=FROZEN/f"reference-{name}-L{depth}-d{dim}-s{seed}.json"
    if phase=="fit":
        frozen={}
        for family in ("pool","layer","compile"):
            nominees=[]
            for d in (1,3):
                path=FROZEN/f"profile-{name}-L{d}-s{seed}-{rate}.json"
                c=json.loads(path.read_text())["choices"][family]
                nominees.append(dict(c,depth=d,freeze=digest(path)))
            frozen[family]=max(nominees,key=lambda c:c["select"])
        record=dict(trained=trained,primary_query_rate=rate,choices=frozen)
        content=json.dumps(record,indent=1,sort_keys=True)+"\n"
        if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
            if seal.read_text()!=content:raise ValueError("reference sensitivity nomination mismatch")
        else:seal.write_text(content)
        return
    check_frozen(seal)
    rec=json.loads(seal.read_text());assert trained==rec["trained"]
    base=Backbone(name,1,seed);v=View(name,"test",256,base.groups)
    output=dict(users=v.users)
    for f,c in rec["choices"].items():
        model=Portable.load(model_dir(name,c["depth"],seed)/"packets"/(c["hash"]+".npz"))
        assert fingerprint(model)==c["hash"]
        k=c["query_kind"]
        metrics,size=scoring(model,k,compress(model,k),v)
        assert size==16+rate+256*(4+rate)
        output[f+"_ndcg"]=metrics["ndcg"];output[f+"_recall"]=metrics["recall"]
    for key in (("native","pooled","pooled_best") if depth==2 else ("native","pooled")):
        if depth==2:
            path=folder/{"native":"published-native.npz","pooled":"published-fused.npz","pooled_best":"published-fused-best.npz"}[key]
            assert digest(path)==trained[key+"_hash"]
            with np.load(path) as z:
                metrics,size=nativecode.evaluate(z["query"],z["items"],dim,depth+1,0 if key=="native" else trained[key+"_mode"],v)
        else:
            path=folder/("published-high.npz" if key=="native" else "published-pool.npz")
            model=Portable.load(path)
            assert fingerprint(model)==trained["high_hash" if key=="native" else "pooled_hash"]
            qfile=folder/("published-query.npy" if key=="native" else "published-pool-query.npy")
            assert digest(qfile)==trained["native_query_sha" if key=="native" else "pooled_query_sha"]
            metrics,size=scoring(model,trained["native_kind" if key=="native" else "pooled_kind"],np.load(qfile),v)
        assert size==16+rate+256*(4+rate)
        output[key+"_ndcg"]=metrics["ndcg"];output[key+"_recall"]=metrics["recall"]
    np.savez_compressed(folder/"published-test.npz",**output)
    print(name,depth,dim,seed,"published sensitivity",len(v.users),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("fit","test"));p.add_argument("datasets",nargs="+",choices=CORPORA)
    p.add_argument("--depth",type=int,default=2);p.add_argument("--dims",nargs="+",type=int,default=[32,96])
    p.add_argument("--seeds",nargs="+",type=int,default=[2020])
    a=p.parse_args()
    for ds in a.datasets:
        for seed in a.seeds:
            for dim in a.dims:run(ds,a.depth,dim,seed,a.phase)
