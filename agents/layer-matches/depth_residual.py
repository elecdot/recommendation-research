"""Follow up the three-hop/24-byte four-depth exception with controlled item inputs."""

import argparse
import json
import os

import numpy as np
from scipy import sparse
from scipy.linalg import hadamard
import torch

from codec import byte_view,pack_indices
from data import ART,FROZEN,check_frozen,labels_at,manifest_text,model_dir
from deployment import Portable,from_builder
from extended import fitted_weights
import extended
from inference import EXTERNAL,bounds
from methods import Builder,Spec
import nodepool
from nominate import fingerprint,physical_scores
from qat import adapted,fit_one
from ranking import Backbone,DISCOUNTS,View,dot_at
from records import RESULTS,csv_file
from search import nomination
import tagpool
from train import numpy_layers


ORIGINAL=(2020,2027,2034)
FRESH=(2041,2048,2055)


def prepare(name,seed,device,phase):
    model=Backbone(name,3,seed);folder=model_dir(name,3,seed)
    if phase=="develop":
        nomination(model,24);extended.run(name,3,seed,[24]);nodepool.run(name,3,seed,[24]);tagpool.run(name,3,seed,[24])
        return
    cal,sel=[View(name,p,256,model.groups) for p in ("cal","select")]
    selected=json.loads((folder/"search-24.json").read_text())["choices"]["fused"]
    for mode in ("bpr","distill","hard","hard-standard"):
        init=selected if mode!="hard-standard" else dict(spec=Spec("single","s2g4").json(),coeff=[[1,0,0,0]]*3,tag="fixed-standard")
        fit_one(model,24,"fused",mode,init,device,cal,sel)
    fits=[json.loads((folder/f"qat-24-fused-{m}.json").read_text()) for m in ("bpr","distill","hard","hard-standard")]
    best=max(fits,key=lambda x:x["select"])
    if best["best_step"]==600 and best["history"][-1][1]>best["history"][-2][1]:
        init=dict(spec=best["spec"],coeff=best["coeff"],base=best["base"],source_signature=best["signature"])
        fit_one(model,24,"fused","long-"+best["mode"],init,device,cal,sel,restart=best["base"])


def predicted(pooled,raw):
    coef=np.linalg.lstsq(pooled.astype(float),np.hstack(raw).astype(float),rcond=None)[0]
    value=np.split((pooled@coef).astype(np.float32),4,axis=1)
    frac=[float(np.sum((x-v).astype(float)**2)/np.sum(x.astype(float)**2)) for x,v in zip(raw,value)]
    return value,frac


def piecewise_prediction(pooled,raw,feature):
    bins=np.searchsorted(np.quantile(feature,[.25,.5,.75]),feature)
    out=[np.empty_like(x) for x in raw]
    for g in np.unique(bins):
        sel=bins==g
        fitted,_=predicted(pooled[sel],[x[sel] for x in raw])
        for x,y in zip(out,fitted):x[sel]=y
    return out


def freeze(name,seed):
    folder=model_dir(name,3,seed);dest=FROZEN/f"depth-source-{name}-s{seed}.json"
    if dest.exists() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")!="1" and "fixed-drop-3" in json.loads(dest.read_text())["choices"]:return
    model=Backbone(name,3,seed);builder=Builder(model)
    cal,sel=[View(name,p,256,model.groups) for p in ("cal","select")]
    orig_u,orig_i=numpy_layers(model.fit,np.load(folder/"base.npy"),3)
    pred_u,ufrac=predicted(model.up,orig_u);pred_i,ifrac=predicted(model.ip,orig_i)
    degree_i=piecewise_prediction(model.ip,orig_i,np.diff(model.fit.tocsc().indptr))
    norm_i=piecewise_prediction(model.ip,orig_i,np.linalg.norm(model.ip,axis=1))
    best={};catalog=[]
    def save(cls,label,obj,**more):
        v=sel.metrics(physical_scores(obj,sel))["ndcg"].mean()
        c=dict(label=label,select=float(v),bytes=len(obj.block(sel.users[0],sel.ids[0])),**more)
        assert c["bytes"]==7440
        catalog.append(dict(family=cls,**c))
        if cls not in best or c["select"]>best[cls]["select"]:
            f=folder/f"depth24-{cls}.npz";tmp=f.with_suffix(".pending.npz")
            obj.save(tmp);os.replace(tmp,f)
            best[cls]=dict(c,file=f.name,hash=fingerprint(obj))
    # Match the original portfolio's strongest deployable pool-first control.
    if seed in ORIGINAL:
        origin=json.loads((FROZEN/f"{name}-L3-s{seed}-24.json").read_text())
        c=origin["methods"][origin["primary"]["pool"]]
        save("pooled","registered-"+origin["primary"]["pool"],Portable.load(folder/"packets"/(c["hash"]+".npz")))
    else:
        search=json.loads((folder/"search-24.json").read_text())
        good=[c for c in search["finalists"] if c["family"]=="fused"]
        for c in sorted(good,key=lambda x:-x["select"])[:4]:
            save("pooled","PTQ-"+c["tag"],from_builder(builder,Spec(**c["spec"]),c["coeff"]))
        for tag in ("nodepool","tagpool","compiled-pooled-exact","pq-pooled-exact"):
            save("pooled",tag,Portable.load(folder/f"ext-24-{tag}.npz"))
        for f in sorted(folder.glob("qat-24-fused-*.json")):
            q=json.loads(f.read_text())
            ob=from_builder(Builder(adapted(model,folder/q["base"])),Spec(**q["spec"]),q["coeff"])
            save("pooled","QAT-"+q["mode"],ob)
    bases=[]
    for x in orig_i:
        _,e=np.linalg.eigh(x.T.astype(float)@x.astype(float))
        bases.append(e[:,-32:][:,::-1].astype(np.float32))
    def materials(label,gamma,rotate):
        us=pred_u if label=="both-predicted" else orig_u
        if label=="plain-pool":items=[model.ip]*4
        elif label=="degree-predicted":items=degree_i
        elif label=="norm-predicted":items=norm_i
        elif label.startswith(("keep-","drop-")):
            index=int(label.rsplit("-",1)[1])
            items=[raw if ((l==index)==label.startswith("keep-")) else prediction
                   for l,(raw,prediction) in enumerate(zip(orig_i,pred_i))]
        elif gamma==1:items=orig_i
        elif gamma==0:items=pred_i
        else:items=[p+gamma*(raw-p) for p,raw in zip(pred_i,orig_i)]
        qlayers=[];codes=[];decoded=[]
        for j,projection in enumerate(bases):
            mat=projection@(hadamard(32)/np.sqrt(32)).astype(np.float32) if rotate else projection
            item=items[j]@mat;scale=abs(item).mean(axis=1,keepdims=True).astype("<f2")
            codes.append(np.hstack((byte_view(scale,"<f2"),pack_indices(item>=0,1))))
            decoded.append(np.where(item>=0,scale,-scale).astype(np.float32))
            qlayers.append([u@mat for u in us])
        return qlayers,np.hstack(codes),decoded
    def packed(qlayers,rows,w):
        qu=np.stack([sum(w[j,l]*qlayers[j][l] for l in range(4)) for j in range(4)],axis=1)
        return Portable((3,32,0,1),byte_view(qu,"<f2"),rows)
    variants=(("raw",1.),("item-predicted",0.),("both-predicted",0.),("plain-pool",0.),("half-residual",.5),
              ("degree-predicted",0.),("norm-predicted",0.),*((f"keep-{k}",0.) for k in range(4)))
    for label,gamma in variants:
        for rot in (0,1):
            qlayers,rows,decoded=materials(label,gamma,rot)
            feat=np.stack([dot_at(q[cal.users],i,cal.ids) for us,i in zip(qlayers,decoded) for q in us])
            allterms=np.full((4,4),1/16,dtype=np.float32)
            options=[("all",allterms),("diagonal",np.eye(4,dtype=np.float32)/4),
                     ("depth-weighted",np.diag(np.arange(1,5,dtype=np.float32)**2)/30)]
            options += [(f"pairwise-{n}",w) for n,w in enumerate(fitted_weights(feat,cal,allterms))]
            for readout,w in options:
                save(label,f"{readout}-r{rot}",packed(qlayers,rows,w),rotation=rot,W=w.tolist())
    for label,gamma in (*variants[1:],*((f"drop-{k}",0.) for k in range(4))):
        q,rows,_=materials(label,gamma,best["raw"]["rotation"])
        save("fixed-"+label,best["raw"]["label"],packed(q,rows,np.asarray(best["raw"]["W"],dtype=np.float32)))
    pure=("pooled","item-predicted","both-predicted","plain-pool","norm-predicted")
    for alias,keys in (("best-pool-source",pure),("best-pool-degree",(*pure,"degree-predicted")),
                       ("selective",tuple(f"keep-{k}" for k in range(4)))):
        chosen=max(keys,key=lambda k:best[k]["select"])
        best[alias]=dict(best[chosen],chosen_source=chosen)
    out=dict(dataset=name,seed=seed,checkpoint=model.fingerprint,choices=best,all_candidates=catalog,
             item_unpredicted_fraction=ifrac,user_unpredicted_fraction=ufrac,
             degree_item_unpredicted_fraction=[float(np.sum((x-v)**2)/np.sum(x**2)) for x,v in zip(orig_i,degree_i)],
             norm_item_unpredicted_fraction=[float(np.sum((x-v)**2)/np.sum(x**2)) for x,v in zip(orig_i,norm_i)])
    text=manifest_text(out)
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
        if dest.read_text()!=text:raise ValueError("depth residual nomination mismatch")
    else:dest.write_text(text)
    print(name,seed,"four-depth source",[(k,round(x["select"],5)) for k,x in best.items()],flush=True)


def evaluate(name,seed):
    folder=model_dir(name,3,seed);seal=FROZEN/f"depth-source-{name}-s{seed}.json";check_frozen(seal)
    c=json.loads(seal.read_text())["choices"];truth=sparse.load_npz(ART/name/"test.npz")
    for cohort,files in (("fresh",["cloud-order-users.npz"]),("earlier",["candidates-test.npz","candidates-disjoint.npz"])):
        users=[];ids=[]
        for f in files:
            with np.load(ART/name/f) as z:users.append(z["users"]);ids.append(np.sort(z["rank"][:,:256],axis=1))
        view=object.__new__(View);view.users=np.concatenate(users);view.ids=np.vstack(ids)
        view.truth=labels_at(truth,view.users,view.ids);view.counts=truth[view.users].getnnz(axis=1)
        view.inv_ideal=1/np.cumsum(DISCOUNTS)[view.counts.clip(1,10)-1]
        out={"users":view.users}
        for label,rec in c.items():
            obj=Portable.load(folder/rec["file"]);assert fingerprint(obj)==rec["hash"]
            out[label]=view.metrics(physical_scores(obj,view))["ndcg"]
        np.savez_compressed(folder/f"depth-source-{cohort}.npz",**out)
    print(name,seed,"four-depth intervention replayed",flush=True)


def analyze():
    rows=[];levels=[]
    for cohort in ("fresh","earlier"):
        for tag,seeds in (("original",ORIGINAL),("new",FRESH)):
            cells={}
            for name in EXTERNAL:
                run=[]
                for seed in seeds:
                    with np.load(model_dir(name,3,seed)/f"depth-source-{cohort}.npz") as z:
                        run.append({k:z[k] for k in z.files if k!="users"})
                avg={k:np.mean([s[k] for s in run],axis=0) for k in run[0]}
                levels.append(dict(cohort=cohort,seeds=tag,dataset=name,users=len(avg["raw"]),**{k:v.mean() for k,v in avg.items()}))
                for rival in ("pooled","best-pool-source","best-pool-degree","item-predicted","both-predicted","plain-pool",
                              "degree-predicted","norm-predicted","half-residual","selective","fixed-item-predicted","fixed-both-predicted",
                              *(f"fixed-keep-{k}" for k in range(4)),*(f"fixed-drop-{k}" for k in range(4))):
                    cells[name,rival]=avg["raw"]-avg[rival]
            for k,v in bounds(cells).items():rows.append(dict(cohort=cohort,seeds=tag,dataset=k[0],rival=k[1],**v))
    csv_file(RESULTS/"depth-source-quality.csv",levels)
    csv_file(RESULTS/"depth-source-paired.csv",rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("develop","adapt","freeze","test","analyze"))
    p.add_argument("--datasets",nargs="+",choices=EXTERNAL,default=list(EXTERNAL))
    p.add_argument("--seeds",nargs="+",type=int);p.add_argument("--device",choices=("cpu","cuda"),default="cuda")
    a=p.parse_args();torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False
    if a.phase=="analyze":analyze()
    else:
        seeds=a.seeds or (FRESH if a.phase in ("develop","adapt") else (*ORIGINAL,*FRESH))
        for ds in a.datasets:
            for seed in seeds:
                if a.phase in ("develop","adapt"):prepare(ds,seed,a.device,a.phase)
                elif a.phase=="freeze":freeze(ds,seed)
                else:evaluate(ds,seed)
