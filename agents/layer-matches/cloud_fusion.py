"""Use the cloud order carried by the candidate IDs as an equal-byte ranking prior."""

import argparse
import json
import os

import numpy as np
from scipy import sparse

from codec import HEADER
from data import ART,FROZEN,SEEDS,check_frozen,labels_at,manifest_text,model_dir,role_users
from deployment import Portable,score_block
from inference import EXTERNAL,bounds
from nominate import digest,fingerprint,physical_scores
from ranking import DISCOUNTS,View,calibration_scores
from records import RESULTS,csv_file
from retrieval import top_ids


GRID=[(k,l/10) for k in (1,10,60,256) for l in range(1,11)]


def inverse_rank(scores):
    order=np.argsort(-scores,axis=1,kind="stable")
    rank=np.empty_like(order)
    np.put_along_axis(rank,order,np.arange(1,order.shape[1]+1)[None,:],axis=1)
    return rank


def fusion(cloud,model,rule):
    k,w=GRID[rule]
    return (1-w)/(k+cloud) + w/(k+model)


def preference(view,cloud,model):
    results=[]
    for k in (1,10,60,256):
        feat=np.zeros((4,*cloud.shape),dtype=np.float32)
        feat[0]=1/(k+cloud);feat[1]=1/(k+model)
        coeff=np.array([[1-l/10,l/10,0,0] for l in range(1,11)],dtype=np.float32)
        results.extend(calibration_scores(view,feat,coeff)[:,0].tolist())
    top=np.argsort(-np.asarray(results),kind="stable")[:4]
    return int(max(top,key=lambda idx:view.metrics(fusion(cloud,model,idx))["ndcg"].mean()))


def issued(obj,uid,ids,rule):
    block=obj.block(uid,ids)
    magic,n,d,mode,a,b,stages,nb=HEADER.unpack_from(block)
    assert magic==b"LMX1" and nb<2**24
    return HEADER.pack(b"LMR1",n,d,mode,a,b,stages,nb|(rule<<24))+block[16:]


def decode_fusion(block):
    magic,n,d,mode,a,b,stages,field=HEADER.unpack_from(block)
    assert magic==b"LMR1"
    restored=HEADER.pack(b"LMX1",n,d,mode,a,b,stages,field&0xffffff)+block[16:]
    ids,score=score_block(restored)
    order=np.lexsort((ids,-score));ranks=np.empty(n,dtype=int);ranks[order]=np.arange(1,n+1)
    return ids,fusion(np.arange(1,n+1),ranks,field>>24)


def order_only(ids):
    payload=HEADER.pack(b"LMI1",len(ids),0,0,0,0,0,0)+np.asarray(ids,dtype="<u4").tobytes()
    assert len(payload)==16+4*len(ids)
    np.testing.assert_array_equal(np.frombuffer(payload,dtype="<u4",offset=16),ids)
    return payload


def fit(name,depth,seed,rate):
    source=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
    final=FROZEN/f"cloud-{name}-L{depth}-s{seed}-{rate}.json"
    if final.exists() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")!="1":
        prior=json.loads(final.read_text())
        if "cloud_only_bytes" not in prior:
            prior["cloud_only_bytes"]=len(order_only(np.arange(256)))
            final.write_text(manifest_text(prior))
        return
    rec=json.loads(source.read_text());folder=model_dir(name,depth,seed)
    role=np.load(ART/name/"roles.npy")
    cal,sel=[View(name,p,256,np.zeros_like(role)) for p in ("cal","select")]
    c,s=[np.argsort(v.cloud,axis=1)+1 for v in (cal,sel)]
    cloudval=float(sel.metrics(-s)["ndcg"].mean())
    cap=16+256+256*(4+rate)
    methods={};cache={}
    for tag,meta in rec["methods"].items():
        group=meta["family"]
        if group=="control" or meta["bytes"]!=cap:continue
        h=meta["hash"]
        if h not in cache:
            obj=Portable.load(folder/"packets"/(h+".npz"));assert fingerprint(obj)==h
            crank=inverse_rank(physical_scores(obj,cal));srank=inverse_rank(physical_scores(obj,sel))
            rule=preference(cal,c,crank)
            metric=sel.metrics(fusion(s,srank,rule))
            cache[h]=dict(hash=h,rule=rule,k=GRID[rule][0],weight_on_device=GRID[rule][1],
                          select=float(metric["ndcg"].mean()),bytes=cap)
        methods[tag]=dict(cache[h],family=group)
    choice={g:max((t for t,v in methods.items() if v["family"]==g),key=lambda t:methods[t]["select"])
            for g in ("layer","pool","compile")}
    data=dict(parent=digest(source),cloud_select=cloudval,cloud_only_bytes=len(order_only(sel.cloud[0])),choices=choice,methods=methods)
    content=manifest_text(data)
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
        if final.read_text()!=content:raise ValueError("cloud-order nomination mismatch")
    else:final.write_text(content)
    print(name,depth,seed,rate,"cloud fusion validation",cloudval,{g:methods[t]["select"] for g,t in choice.items()},flush=True)


def inventories(name):
    directory=ART/name
    fit,val,test=[sparse.load_npz(directory/f"{s}.npz") for s in ("fit","val","test")]
    roles=np.load(directory/"roles.npy");stop=role_users(name,"stop",val,768)
    users=np.flatnonzero((roles==0)&(test.getnnz(axis=1)>0)&~np.isin(np.arange(len(roles)),stop))
    np.random.default_rng(411).shuffle(users)
    for part in ("cal","select","test","disjoint"):
        with np.load(directory/f"candidates-{part}.npz") as z:assert not np.intersect1d(users,z["users"]).size
    with np.load(directory/"cloud.npz") as z:u,i=z["user"],z["item"]
    seen=fit+val;rank=[]
    for start in range(0,len(users),96):
        ids=users[start:start+96];scores=u[ids]@i.T
        rr,cc=seen[ids].nonzero();scores[rr,cc]=-np.inf
        rank.append(top_ids(scores,256))
    np.savez(directory/"cloud-order-users.npz",users=users,rank=np.vstack(rank))
    print(name,"unseen cloud-order users",len(users),flush=True)


def evaluate(name,depth,seed,rate,cohort="fresh"):
    directory=ART/name;folder=model_dir(name,depth,seed)
    seal=FROZEN/f"cloud-{name}-L{depth}-s{seed}-{rate}.json";check_frozen(seal)
    record=json.loads(seal.read_text())
    parent=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json";assert record["parent"]==digest(parent)
    if cohort=="fresh":
        with np.load(directory/"cloud-order-users.npz") as z:users=z["users"];cloud=z["rank"]
    else:
        batches=[];rankings=[]
        for source in ("candidates-test.npz","candidates-disjoint.npz"):
            with np.load(directory/source) as z:
                batches.append(z["users"]);rankings.append(z["rank"][:,:256])
        users=np.concatenate(batches);cloud=np.vstack(rankings)
    view=object.__new__(View);view.users=users;view.ids=np.sort(cloud,axis=1)
    truth=sparse.load_npz(directory/"test.npz");view.truth=labels_at(truth,users,view.ids)
    view.counts=truth[users].getnnz(axis=1);view.inv_ideal=1/np.cumsum(DISCOUNTS)[view.counts.clip(1,10)-1]
    crank=np.argsort(cloud,axis=1)+1
    out={"users":users,"cloud_ndcg":view.metrics(-crank)["ndcg"]}
    assert len(order_only(cloud[0]))==record.get("cloud_only_bytes",1040)
    for family,key in record["choices"].items():
        c=record["methods"][key];obj=Portable.load(folder/"packets"/(c["hash"]+".npz"))
        assert fingerprint(obj)==c["hash"]
        score=physical_scores(obj,view)
        metric=view.metrics(fusion(crank,inverse_rank(score),c["rule"]))
        out[family+"_ndcg"]=metric["ndcg"]
        out[family+"_unblended"]=view.metrics(score)["ndcg"]
        use_list=record["cloud_select"]>=c["select"]
        out[family+"_fallback"]=out["cloud_ndcg"] if use_list else metric["ndcg"]
        out[family+"_fallback_bytes"]=np.repeat(1040 if use_list else c["bytes"],len(users))
        for r in range(0,len(users),251):
            b=issued(obj,users[r],cloud[r],c["rule"]);assert len(b)==c["bytes"]
            ids,s=decode_fusion(b)
            np.testing.assert_array_equal(ids[np.lexsort((ids,-s))[:10]],metric["top"][r])
    prefix="cloud-order" if cohort=="fresh" else "cloud-order-earlier"
    np.savez_compressed(folder/f"{prefix}-{rate}.npz",**out)
    print(name,depth,seed,rate,"cloud prior",cohort,len(users),flush=True)


def analyze(cohort="fresh"):
    cells={};rows=[]
    prefix="cloud-order" if cohort=="fresh" else "cloud-order-earlier"
    for ds in EXTERNAL:
        for d in (1,3):
            for rate in (24,48):
                data=[]
                for s in SEEDS:
                    with np.load(model_dir(ds,d,s)/f"{prefix}-{rate}.npz") as z:
                        data.append({k:z[k] for k in z.files if k!="users"})
                avg={k:np.mean([x[k] for x in data],axis=0) for k in data[0]}
                rows.append(dict(dataset=ds,depth=d,rate=rate,users=len(avg["cloud_ndcg"]),**{k:v.mean() for k,v in avg.items()}))
                for label,a,b in (("layer-pool","layer_ndcg","pool_ndcg"),("pool-cloud","pool_ndcg","cloud_ndcg"),
                                  ("layer-cloud","layer_ndcg","cloud_ndcg"),("fallback","layer_fallback","pool_fallback")):
                    cells[ds,d,rate,label]=avg[a]-avg[b]
    csv_file(RESULTS/f"{prefix}-quality.csv",rows)
    csv_file(RESULTS/f"{prefix}-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],contrast=k[3],**v) for k,v in bounds(cells).items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=("fit","inventories","test","analyze"))
    p.add_argument("--datasets",choices=EXTERNAL,nargs="+",default=list(EXTERNAL))
    p.add_argument("--cohort",choices=("fresh","earlier"),default="fresh");a=p.parse_args()
    if a.phase=="analyze":analyze(a.cohort)
    else:
        for n in a.datasets:
            if a.phase=="inventories":inventories(n);continue
            for d in (1,3):
                for s in SEEDS:
                    for r in (24,48):
                        if a.phase=="fit":fit(n,d,s,r)
                        else:evaluate(n,d,s,r,a.cohort)
