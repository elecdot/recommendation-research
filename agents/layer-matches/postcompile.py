"""Compile the exact selected layered *deployed* score, including fine-tuning and tags."""

import argparse
import json
import os

import numpy as np

from codec import BY_RATE
from data import ART,CORPORA
from deployment import low_rank_code,vectors
from extended import Contest,binary_single,compile_score
from nominate import candidates,digest,fingerprint,physical_scores
from ranking import Backbone,ROT,View,dot_at
from train import model_dir


def exposure_corrections(q,i,x,y,anchors,inventory):
    """Per-item ridge corrections estimated from at most 24 earlier exposed users."""
    p=dot_at(q[anchors],i,inventory)
    r=dot_at(x[anchors],y,inventory)-p
    flat=inventory.ravel()
    order=np.argsort(flat,kind="stable")
    ids,starts,counts=np.unique(flat[order],return_counts=True,return_index=True)
    counts=np.minimum(counts,24)
    coeffs=(0.25,2.0)
    outputs=[i.copy() for _ in coeffs]
    penalty=float(np.mean(np.sum(q[anchors]**2,axis=1)))
    for count in np.unique(counts):
        group=np.flatnonzero(counts==count)
        eye=np.eye(count,dtype=np.float64)
        for start in range(0,len(group),256):
            ix=group[start:start+256]
            offsets=order[starts[ix,None]+np.arange(count)]
            design=q[anchors[offsets//inventory.shape[1]]].astype(float)
            rhs=r.ravel()[offsets].astype(float)
            gram=design@design.transpose(0,2,1)
            for factor,adjusted in zip(coeffs,outputs):
                dual=np.linalg.solve(gram+factor*penalty*eye,rhs[:,:,None])
                adjusted[ids[ix]]+=(design.transpose(0,2,1)@dual)[:,:,0].astype(np.float32)
    return outputs


def run(name,depth,seed,rates):
    model=Backbone(name,depth,seed)
    folder=model_dir(name,depth,seed)
    cal,sel=[View(name,p,256,model.groups) for p in ("cal","select")]
    freq=1+np.bincount(cal.ids.ravel(),minlength=model.fit.shape[1])
    role=np.load(ART/name/"roles.npy")
    anchors=np.random.default_rng(7111).permutation(np.flatnonzero(role==0))[:4096]
    items=np.load(ART/name/"train-pool.npy",mmap_mode="r")[anchors]
    for rate in rates:
        output=folder/f"postcompile-{rate}.json"
        revision=digest(folder/f"refinement-{rate}.json")
        inputs=[folder/f"{tag}-{rate}.json" for tag in ("refinement","routing","exposure","extended","node","tagpool","search")]
        inputs.extend(sorted(folder.glob(f"qat-{rate}-*.json")))
        if depth==3:inputs.append(folder/f"fourqat-{rate}.json")
        input_hashes={p.name:digest(p) for p in inputs}
        if output.exists() and json.loads(output.read_text()).get("inputs")==input_hashes: continue
        best=-np.inf; obj=None; label=None
        for key,family,c,recipe in candidates(model,rate,True,include_post=False):
            if family!="layer": continue
            metric=sel.metrics(physical_scores(c,sel))["ndcg"].mean()
            if metric>best: best=float(metric);obj=c;label=key
        qs,tabs=vectors(obj.layout,obj.queries,obj.rows,obj.book)
        x,y=np.hstack(qs),np.hstack(tabs)
        contest=Contest(cal,sel,folder,rate)
        for weighted in (False,True):
            q,i,lost=compile_score(x,y,freq if weighted else None)
            corrected=exposure_corrections(q,i,x,y,anchors,items)
            for correction,db in zip(("plain","ridge025","ridge2"),[i,*corrected]):
                prefix=f"{'weighted' if weighted else 'uniform'}-{correction}"
                contest.add("postcompile-cap",prefix+"-reduced",low_rank_code(q,db,rate),discard=lost)
                for rot in (0,1):
                    query,table=(q@ROT,db@ROT) if rot else (q,db)
                    for kind in BY_RATE[rate]:
                        value=binary_single(query,table,kind)
                        namecode=f"{prefix}-{kind}-r{rot}"
                        contest.add("postcompile-exact",namecode,value,discard=lost)
        rec=dict(teacher=label,teacher_hash=fingerprint(obj),teacher_select=best,refinement_sha256=revision,inputs=input_hashes,choices=contest.best,
                 candidates=contest.rows,anchors=len(anchors))
        temp=output.with_suffix(".tmp");temp.write_text(json.dumps(rec,indent=2)+"\n");os.replace(temp,output)
        print(name,depth,seed,rate,label,best,contest.best["postcompile-exact"]["select"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=CORPORA);p.add_argument("depth",type=int);p.add_argument("seed",type=int)
    p.add_argument("--rates",nargs="+",type=int,default=[24,48])
    args=p.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates)
