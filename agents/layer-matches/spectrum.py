"""Label-free positive control: change the strength of independent score modes."""

import argparse
import json

import numpy as np

from codec import BY_RATE,KINDS,Table,byte_view
from data import CORPORA
from deployment import Portable
from extended import binary_single,factor_teachers
from methods import Builder
from ranking import Backbone,ROT,View,dot_at
from train import model_dir


def spectrum(left,right):
    qu,ru=np.linalg.qr(left.astype(float),mode="reduced")
    qi,ri=np.linalg.qr(right.astype(float),mode="reduced")
    x,s,y=np.linalg.svd(ru@ri.T,full_matrices=False)
    return (qu@x).astype(np.float32),s,(qi@y.T).astype(np.float32)


def overlap(scores, target):
    top=np.argsort(-scores,axis=1,kind="stable")[:,:10]
    return np.any(top[:,:,None]==target[:,None,:],axis=2).mean(axis=1)


def compressed(left,right,depths,kind,rot):
    if depths==1:
        q,i=left[:,:64],right[:,:64]
        return binary_single(q@ROT if rot else q,i@ROT if rot else i,kind)
    # Interleave sorted singular modes so the two equal-width codes have comparable energy.
    q=[left[:,offset::2].copy() for offset in (0,1)]
    it=[right[:,offset::2].copy() for offset in (0,1)]
    if rot:
        q=[x@ROT for x in q];it=[x@ROT for x in it]
    rows=np.hstack([Table.build(x,kind).rows for x in it])
    idx=KINDS.index(kind)
    return Portable((0,idx,idx,1),byte_view(np.stack(q,axis=1),"<f2"),rows)


def run(name,depth,seed,part):
    model=Backbone(name,depth,seed)
    folder=model_dir(name,depth,seed)
    cal,view=[View(name,p,256,model.groups) for p in ("cal",part)]
    if part=="test":
        for key in ("users","cloud","ids","truth","counts","inv_ideal","groups"):
            setattr(view,key,getattr(view,key)[:2048])
    dummy=json.loads((folder/"search-24.json").read_text())["choices"]["layer"]
    gen=factor_teachers(model,24,cal,Builder(model),dummy)
    for label,left,right in gen:
        if label=="degree": break
    u,s,i=spectrum(left,right)
    base_energy=np.sum(s[:64]**2)
    extra_energy=np.sum(s[64:]**2)
    records=[];outcomes={"users":view.users}
    if extra_energy < 1e-16*base_energy:
        (folder/f"spectrum-{part}.json").write_text("[]\n")
        return
    natural=extra_energy/(base_energy+extra_energy)
    powers={"power-0.75":0.75,"sqrt-spectrum":0.5,"power-0.375":0.375,"power-0.25":0.25,"flat128":0.0}
    for setting,rho in (("natural",natural),("zero",0.),("5pct",0.05),("20pct",0.2),("50pct",0.5),
                        *((label,None) for label in powers)):
        modified=s.copy()
        if rho is not None:
            modified[64:]*=np.sqrt((rho/(1-rho))*base_energy/extra_energy)
        else:
            # These are deliberately constructed score targets. Keep singular
            # directions and total energy, changing only the concentration.
            modified=s**powers[setting]
            modified*=np.linalg.norm(s)/np.linalg.norm(modified)
            rho=float(np.sum(modified[64:]**2)/np.sum(modified**2))
        order=np.argsort(-modified,kind="stable")
        root=np.sqrt(modified[order]).astype(np.float32)
        left=u[:,order]*root;right=i[:,order]*root
        discard=np.sum(modified[order][64:]**2)/np.sum(modified**2)
        ref={}
        for tag,v in (("cal",cal),("out",view)):
            ref[tag]=np.argsort(-dot_at(left[v.users],right,v.ids),axis=1,kind="stable")[:,:10]
        for rate in (24,48):
            for channels in (1,2):
                best=None
                for kind in BY_RATE[rate//channels]:
                    for rotate in (False,True):
                        obj=compressed(left,right,channels,kind,rotate)
                        scores,_=obj.score(cal)
                        fit=float(overlap(scores,ref["cal"]).mean())
                        if best is None or fit>best[0]:
                            best=(fit,kind,rotate,obj)
                fit,kind,rotate,obj=best
                scores,nbytes=obj.score(view)
                fidelity=overlap(scores,ref["out"])
                true_fp,true_q=None,None
                if setting=="natural":
                    width=64*channels
                    fp=dot_at(left[view.users,:width],right[:,:width],view.ids)
                    fpm=view.metrics(fp)["ndcg"];qm=view.metrics(scores)["ndcg"]
                    outcomes[f"{rate}-{channels}-fp"]=fpm
                    outcomes[f"{rate}-{channels}-q"]=qm
                    true_fp,true_q=float(fpm.mean()),float(qm.mean())
                records.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,setting=setting,
                                    target_mode_energy=float(rho),best_rank64_discard=float(discard),
                                    channels=channels,codec=kind,rotated=rotate,bytes=nbytes,cal_overlap=fit,
                                    overlap=float(fidelity.mean()),users=len(fidelity),
                                    natural_fp_ndcg=true_fp,natural_q_ndcg=true_q))
    (folder/f"spectrum-{part}.json").write_text(json.dumps(records,indent=2)+"\n")
    np.savez_compressed(folder/f"spectrum-{part}.npz",**outcomes)
    print(name,depth,seed,part,"score-spectrum controls",len(records),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=CORPORA);p.add_argument("depth",type=int);p.add_argument("seed",type=int)
    p.add_argument("--part",choices=("select","test"),default="select")
    args=p.parse_args()
    run(args.dataset,args.depth,args.seed,args.part)
