"""Re-nominate the frozen candidate scorers for the entire unseen catalog."""

import argparse
import json
import os

import numpy as np
from scipy import sparse
import torch

from catalog import score
from data import ART,FROZEN,SEEDS,check_frozen,labels_at,manifest_text,model_dir
from deployment import Portable,vectors
from inference import EXTERNAL,bounds
from nominate import digest,fingerprint,physical_scores
from ranking import DISCOUNTS,View
from records import RESULTS,csv_file


def ranked(obj,users,seen,labels,device):
    u,i=vectors(obj.layout,obj.queries,obj.rows,obj.book)
    return score(u,i,users,seen,labels,device)


def cost(obj,n):
    return sum(len(obj.block(0,np.arange(j,min(j+65535,n),dtype=np.uint32))) for j in range(0,n,65535))


def local_view(users,ids,labels):
    v=object.__new__(View);v.users=users;v.ids=np.sort(ids,axis=1)
    v.truth=labels_at(labels,users,v.ids);v.counts=labels[users].getnnz(axis=1)
    v.inv_ideal=1/np.cumsum(DISCOUNTS)[v.counts.clip(1,10)-1]
    return v


def fit(name,depth,seed,rate,device,inventory=0):
    folder=model_dir(name,depth,seed)
    prefix=f"inventory{inventory}" if inventory else "catalog"
    path=FROZEN/f"{prefix}-{name}-L{depth}-s{seed}-{rate}.json"
    if path.exists() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")!="1":return
    original=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
    rec=json.loads(original.read_text())
    fit=sparse.load_npz(ART/name/"fit.npz");val=sparse.load_npz(ART/name/"val.npz")
    with np.load(ART/name/"candidates-cal.npz") as z:
        cal=z["users"][:384];calview=local_view(cal,z["rank"][:len(cal),:inventory],val) if inventory else None
    with np.load(ART/name/"candidates-select.npz") as z:
        sel=z["users"];selview=local_view(sel,z["rank"][:,:inventory],val) if inventory else None
    size_target=inventory or fit.shape[1]
    chunks=(size_target+65534)//65535
    cap=size_target*(4+rate)+chunks*(16+256)
    screened={};rows=[];selection={}
    for tag,m in rec["methods"].items():
        if m["family"]=="control":continue
        h=m["hash"]
        if h not in screened:
            obj=Portable.load(folder/"packets"/(h+".npz"))
            assert fingerprint(obj)==h
            size=cost(obj,size_target)
            if size<=cap:
                quality=calview.metrics(physical_scores(obj,calview))["ndcg"] if inventory else ranked(obj,cal,fit,val,device)[0]
                screened[h]=(float(quality.mean()),size)
            else:screened[h]=(None,size)
        ndcg,size=screened[h]
        if ndcg is not None:rows.append(dict(tag=tag,hash=h,family=m["family"],cal=ndcg,bytes=size,one=m["one_query"]))
    rolls={"layer":[r for r in rows if r["family"]=="layer"],"pool":[r for r in rows if r["family"]=="pool"],
           "one":[r for r in rows if r["one"]],"compiled":[r for r in rows if r["family"]=="compile"]}
    nominees={}
    for group,menu in rolls.items():
        for limit in ("exact","cap"):
            eligible=sorted((r for r in menu if limit=="cap" or r["bytes"]==cap),key=lambda r:-r["cal"])
            parsed=set();short=[]
            for r in eligible:
                if r["hash"] not in parsed:
                    short.append(r);parsed.add(r["hash"])
                if len(short)==6:break
            old=next((r for r in rows if r["tag"]==rec["primary"][group if group in rec["primary"] else "compiled"]),None)
            if old is not None and old in eligible and old not in short:short.append(old)
            for r in short:
                h=r["hash"]
                if h not in selection:
                    obj=Portable.load(folder/"packets"/(h+".npz"))
                    quality=selview.metrics(physical_scores(obj,selview))["ndcg"] if inventory else ranked(obj,sel,fit,val,device)[0]
                    selection[h]=float(quality.mean())
                r["select"]=selection[h]
            nominees[group+"-"+limit]=max(short,key=lambda r:(r["select"],-r["bytes"]))
    value=dict(dataset=name,depth=depth,seed=seed,rate=rate,parent=digest(original),cal=len(cal),select=len(sel),
               cap=cap,chunks=chunks,choices=nominees,all_candidates=rows)
    content=manifest_text(value)
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
        if path.read_text()!=content:raise ValueError("catalog nomination mismatch")
    else:path.write_text(content)
    print(name,depth,seed,rate,prefix,"reselection",[(k,v["tag"]) for k,v in nominees.items() if k.endswith("exact")],flush=True)


def evaluate(name,depth,seed,rate,device,inventory=0):
    folder=model_dir(name,depth,seed)
    prefix=f"inventory{inventory}" if inventory else "catalog"
    path=FROZEN/f"{prefix}-{name}-L{depth}-s{seed}-{rate}.json";check_frozen(path)
    record=json.loads(path.read_text());choices=record["choices"]
    source=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
    assert record["parent"]==digest(source)
    parent=json.loads(source.read_text())
    for f in ("pool","layer","one"):
        m=parent["methods"][parent["primary"][f]]
        choices["previous-"+f]=dict(hash=m["hash"])
    if depth==1 and rate==48:
        for tag in ("ptq-pool","ptq-original","qat-fused-bpr","qat-fused-distill","qat-fused-hard","qat-fused-hard-standard"):
            choices[tag]=dict(hash=parent["methods"][tag]["hash"])
    with np.load(ART/name/"candidates-disjoint.npz") as z:
        users=z["users"][:4096];shortlist=np.sort(z["rank"][:4096],axis=1)
    seen=sparse.load_npz(ART/name/"fit.npz")+sparse.load_npz(ART/name/"val.npz")
    truth=sparse.load_npz(ART/name/"test.npz")
    view=local_view(users,shortlist,truth)
    if inventory:
        with np.load(ART/name/f"candidates-disjoint-{inventory}.npz") as z:
            np.testing.assert_array_equal(users,z["users"][:len(users)])
            larger=local_view(users,z["rank"][:len(users),:inventory],truth)
    cache={};short_cache={};out={"users":users}
    for role,c in choices.items():
        h=c["hash"]
        if h not in cache:
            obj=Portable.load(folder/"packets"/(h+".npz"));assert fingerprint(obj)==h
            if inventory:
                metrics=larger.metrics(physical_scores(obj,larger));cache[h]=(metrics["ndcg"],metrics["recall"])
            else:cache[h]=ranked(obj,users,seen,truth,device)
            if depth==1 and rate==48:
                short_cache[h]=view.metrics(physical_scores(obj,view))["ndcg"]
        out[role+"_ndcg"],out[role+"_recall"]=cache[h]
        if h in short_cache:out[role+"_shortlist_ndcg"]=short_cache[h]
    np.savez_compressed(folder/f"{prefix}-reselected-{rate}.npz",**out)
    print(name,depth,seed,rate,"disjoint",prefix,len(users),flush=True)


def analyze(inventory=0):
    prefix=f"inventory{inventory}" if inventory else "catalog"
    cells={};quality=[];training=[]
    for name in EXTERNAL:
        for depth in (1,3):
            for rate in (24,48):
                data=[]
                for seed in SEEDS:
                    with np.load(model_dir(name,depth,seed)/f"{prefix}-reselected-{rate}.npz") as z:
                        data.append({r:z[r+"_ndcg"] for r in ("layer-exact","pool-exact","one-exact","layer-cap","pool-cap",
                                                                "previous-pool","previous-layer","previous-one")})
                        if depth==1 and rate==48:
                            for label,a,b in (("hard-minus-distill","qat-fused-hard","qat-fused-distill"),
                                              ("nominated-pool-minus-PTQ","previous-pool","ptq-pool"),
                                              ("transferred-layer-minus-pool","previous-layer","previous-pool")):
                                small=(z[a+"_shortlist_ndcg"]-z[b+"_shortlist_ndcg"]).mean()
                                whole=(z[a+"_ndcg"]-z[b+"_ndcg"]).mean()
                                training.append(dict(dataset=name,seed=seed,comparison=label,users=len(z["users"]),
                                                     shortlist_delta=small,target_inventory=prefix,target_delta=whole,interaction=whole-small))
                k=name,depth,rate
                means={r:np.mean(np.stack([x[r] for x in data]),axis=0) for r in data[0]}
                quality.append(dict(dataset=name,depth=depth,rate=rate,users=len(means["layer-exact"]),
                                    **{r:float(v.mean()) for r,v in means.items()}))
                for label,a,b in (("reselected","layer-exact","pool-exact"),("transferred","previous-layer","previous-pool"),
                                  ("one-vector","layer-exact","one-exact"),("inside-cap","layer-cap","pool-cap")):
                    cells[(*k,label)]=means[a]-means[b]
    csv_file(RESULTS/f"{prefix}-reselected-quality.csv",quality)
    out=[]
    for label in ("reselected","transferred","one-vector","inside-cap"):
        family={k:v for k,v in cells.items() if k[-1]==label}
        for k,x in bounds(family).items():out.append(dict(dataset=k[0],depth=k[1],rate=k[2],analysis=label,**x))
    csv_file(RESULTS/f"{prefix}-reselected-paired.csv",out)
    csv_file(RESULTS/f"{prefix}-training-interaction.csv",training)


def inventory_curve():
    cells={}
    for name in EXTERNAL:
        seeds=[]
        for seed in SEEDS:
            folder=model_dir(name,1,seed)
            with np.load(folder/"catalog-reselected-48.npz") as a,np.load(folder/"inventory1024-reselected-48.npz") as b:
                np.testing.assert_array_equal(a["users"],b["users"])
                small=a["previous-layer_shortlist_ndcg"]-a["previous-pool_shortlist_ndcg"]
                vals={("256","transferred"):small,("256","reselected"):small}
                for n,z in (("1024",b),("catalog",a)):
                    vals[n,"transferred"]=z["previous-layer_ndcg"]-z["previous-pool_ndcg"]
                    vals[n,"reselected"]=z["layer-exact_ndcg"]-z["pool-exact_ndcg"]
                seeds.append(vals)
        for k in seeds[0]:cells[(name,*k)]=np.mean([s[k] for s in seeds],axis=0)
    csv_file(RESULTS/"inventory-curve.csv",[dict(dataset=k[0],inventory=k[1],selection=k[2],**v) for k,v in bounds(cells).items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("fit","test","analyze","curve"));p.add_argument("--datasets",nargs="+",choices=EXTERNAL,default=list(EXTERNAL))
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu");p.add_argument("--depths",nargs="+",type=int,default=[1,3])
    p.add_argument("--inventory",choices=(0,1024),type=int,default=0)
    p.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS));p.add_argument("--rates",nargs="+",type=int,default=[24,48])
    a=p.parse_args();torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False
    if a.phase=="curve":inventory_curve()
    elif a.phase=="analyze":analyze(a.inventory)
    else:
        for ds in a.datasets:
            for d in a.depths:
                for seed in a.seeds:
                    for rate in a.rates:(fit if a.phase=="fit" else evaluate)(ds,d,seed,rate,a.device,a.inventory)
