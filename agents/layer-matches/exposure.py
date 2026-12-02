"""Test rating-independent routing under the retrieved query–item distribution."""

import argparse
from hashlib import sha256
import json
import os

import numpy as np

from codec import Table,byte_view
from data import ART,CORPORA
from extended import Contest,factor_teachers
from methods import Builder
from ranking import Backbone,ROT,View,dot_at
from routing import orthogonal_residual,shuffle_route,tagged
from train import model_dir


def uniform_gains(q, z, main, aux, coarse, correction, detail):
    # This form retains the cross moment as well as the rounding of each query.
    a=np.hstack((q,z)).astype(float)
    b=a.astype(np.float16).astype(float)
    target=np.hstack((main,aux)).astype(float)
    covariance=(b.T@b)/len(b)
    residual=target@((a.T@b)/len(b))-coarse@covariance[:64]
    output=[]
    for section,code in enumerate((correction,detail)):
        sl=slice(64*section,64*(section+1))
        output.append(np.einsum("ij,ij->i",2*residual[:,sl]-code@covariance[sl,sl],code))
    return output


def observed_gains(users,ids,q,z,main,aux,coarse,correction,detail):
    totals=np.zeros((3,len(main)))
    for start in range(0,len(users),96):
        index=users[start:start+96]; items=ids[start:start+96]
        q0,q1=q[index],z[index]
        p,r=q0.astype(np.float16).astype(np.float32),q1.astype(np.float16).astype(np.float32)
        error=dot_at(q0,main,items)+dot_at(q1,aux,items)-dot_at(p,coarse,items)
        refine,layer=dot_at(p,correction,items),dot_at(r,detail,items)
        flat=items.ravel()
        totals[0]+=np.bincount(flat,minlength=len(main))
        for nr,inc in enumerate((refine,layer),1):
            totals[nr]+=np.bincount(flat,weights=(inc*(2*error-inc)).ravel(),minlength=len(main))
    return totals


def setup(model,rate,cal):
    folder=model_dir(model.name,model.depth,model.seed)
    route=json.loads((folder/f"routing-{rate}.json").read_text())["choices"]["route-route"]
    source,k1,k2,rot=route["name"].rsplit("-",3)
    chosen=json.loads((folder/f"search-{rate}.json").read_text())["choices"]["layer"]
    for teacher,left,right in factor_teachers(model,rate,cal,Builder(model),chosen):
        if teacher==source:
            break
    else:
        raise ValueError(source)
    values=orthogonal_residual(left,right)
    q,z,main,aux=[np.asarray(x@ROT if rot=="r1" else x,dtype=np.float32) for x in values]
    first=Table.build(main,k1)
    coarse=first.vectors()
    correction,detail=Table.build(main-coarse,k2),Table.build(aux,k2)
    vecs=(q,z,main,aux,coarse,correction.vectors(),detail.vectors())
    wire=byte_view(np.stack((q,z),axis=1),"<f2")
    return route,vecs,(wire,first,correction,detail)


def run(name,depth,seed,rates,part):
    model=Backbone(name,depth,seed)
    folder=model_dir(name,depth,seed)
    cal,sel=[View(name,p,256,model.groups) for p in ("cal","select")]
    role=np.load(ART/name/"roles.npy")
    anchors=np.flatnonzero(role==0)
    anchors=np.random.default_rng(706).permutation(anchors)[:4096]
    pool=np.load(ART/name/"train-pool.npy",mmap_mode="r")[anchors]
    degree=np.diff(model.fit.tocsc().indptr)
    for rate in rates:
        out=folder/f"exposure-{rate}.json"
        route_hash=sha256((folder/f"routing-{rate}.json").read_bytes()).hexdigest()
        if part=="select" and out.exists() and json.loads(out.read_text()).get("route_hash")==route_hash: continue
        orig,vecs,wire=setup(model,rate,cal)
        prior=uniform_gains(*vecs)
        count,r,d=observed_gains(anchors,pool,*vecs)
        if part=="select":
            contest=Contest(cal,sel,folder,rate)
            options=[]
            for k in (2.,16.,128.):
                vr=(r+k*prior[0])/(count+k); vd=(d+k*prior[1])/(count+k)
                for threshold in (0.0625,0.25,1.,4.):
                    mask=vd>threshold*vr
                    quality=cal.metrics(tagged(*wire,mask).score(cal)[0])["ndcg"].mean()
                    options.append((float(quality),k,threshold,mask))
            _,k,t,selected=max(options,key=lambda x:x[0])
            for label,mask in (("exposure",selected),("exposure-shuffle",shuffle_route(selected,degree)),
                               ("exposure-uniform",prior[1]>t*prior[0])):
                contest.add(label,orig["name"],tagged(*wire,mask),prior=k,threshold=t,
                            detail_fraction=float(mask.mean()))
            record=dict(checkpoint=model.fingerprint,route_hash=route_hash,choices=contest.best,anchors=len(anchors),
                        seen_items=int((count>0).sum()))
            tmp=out.with_suffix(".tmp")
            tmp.write_text(json.dumps(record,indent=2)+"\n"); os.replace(tmp,out)
            print(name,depth,seed,rate,"exposure",contest.best["exposure"]["select"],flush=True)
        else:
            view=View(name,"test",256,model.groups)
            actual,gr,gd=observed_gains(view.users[:4096],view.ids[:4096],*vecs)
            choice=json.loads(out.read_text())["choices"]["exposure"]
            k,t=choice["prior"],choice["threshold"]
            vr=(r+k*prior[0])/(count+k); vd=(d+k*prior[1])/(count+k)
            policies={"all-refine":np.zeros(len(actual),bool),"all-detail":np.ones(len(actual),bool),
                      "uniform-unit":prior[1]>prior[0],"exposure-unit":vd>vr,
                      "nominated":vd>t*vr,"shuffle":shuffle_route(vd>t*vr,degree)}
            rows=[]
            for tag,mask in policies.items():
                rows.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,policy=tag,
                                 catalog_fraction=float(mask.mean()),exposed_fraction=float(actual@mask/actual.sum()),
                                 mse_gain_over_refine=float((gd-gr)@mask/actual.sum()),
                                 oracle_item_gain=float(np.maximum(gd-gr,0).sum()/actual.sum())))
            (folder/f"exposure-audit-{rate}.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--rates",nargs="+",type=int,default=[24,48])
    parser.add_argument("--part",choices=("select","test"),default="select")
    args=parser.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates,args.part)
