"""Adapt all four depth codes of a three-hop backbone to the serving precision."""

import argparse
import json
import os

import numpy as np
from scipy.linalg import hadamard
import torch
from torch.nn import functional as F

from codec import byte_view, pack_indices
from data import ART,CORPORA,SEEDS
from deployment import Portable,f8_bytes
from ranking import Backbone,View
from train import Triples,layers,model_dir,numpy_layers,torch_graph


def run(name,seed,rate,device):
    folder=model_dir(name,3,seed)
    target=folder/f"fourqat-{rate}.json"
    if target.exists():
        return
    start=json.loads((folder/f"extended-{rate}.json").read_text())["choices"]["four"]
    model=Backbone(name,3,seed)
    cal,sel=[View(name,s,256,model.groups) for s in ("cal","select")]
    init=np.load(folder/"base.npy")
    _, items=numpy_layers(model.fit,init,3)
    dim=32 if rate==24 else 64
    projections=[]
    for item in items:
        if dim==32:
            _,p=np.linalg.eigh(item.astype(float).T@item.astype(float))
            p=p[:,-32:][:,::-1].astype(np.float32)
        else:
            p=np.eye(64,dtype=np.float32)
        if start["name"].endswith("rot1"):
            p=p@(hadamard(dim)/np.sqrt(dim)).astype(np.float32)
        projections.append(torch.tensor(p,device=device))
    params=torch.nn.Parameter(torch.tensor(init,device=device))
    w=torch.nn.Parameter(torch.tensor(start["coeff"],dtype=torch.float32,device=device))
    opt=torch.optim.Adam([{"params":[params],"lr":0.0005},{"params":[w],"lr":0.001}])
    graph=torch_graph(model.fit,device)
    nu=model.fit.shape[0]
    batch=2048 if name=="lastfm" else 8192
    triples=Triples(model.fit,seed+430)
    hard=np.load(ART/name/"train-hard.npy",mmap_mode="r")
    tu,ti=[torch.tensor(v,device=device) for v in (model.up,model.ip)]

    def transformed(states,user,ids):
        q,i=[],[]
        for j,p in enumerate(projections):
            user_vec=sum(w[j,l]*states[l][user] for l in range(4))@p
            # E4M3 is a literal eight-bit query in the higher-width arm.
            wire=(user_vec.half() if dim==32 else user_vec.to(torch.float8_e4m3fn)).float()
            q.append(user_vec+(wire-user_vec).detach())
            value=states[j][ids+nu]@p
            scale=value.detach().abs().mean(dim=1,keepdim=True)
            if dim==32: scale=scale.half().float()
            decoded=torch.where(value>=0,scale,-scale)
            i.append(value+(decoded-value).detach())
        return q,i

    def physical(states):
        queries, rows=[],[]
        for j,p in enumerate(projections):
            q=(sum(w[j,l]*states[l][:nu] for l in range(4))@p).detach().cpu().numpy()
            v=(states[j][nu:]@p).detach().cpu().numpy()
            scale=np.mean(abs(v),axis=1,keepdims=True)
            rows.append(np.hstack((byte_view(scale,"<f2" if dim==32 else "<f4"),pack_indices(v>=0,1))))
            queries.append(q)
        q=np.stack(queries,axis=1)
        qb=byte_view(q,"<f2") if dim==32 else f8_bytes(q).reshape(nu,-1)
        return Portable((3,dim,0,1),qb,np.hstack(rows))

    best,best_step,log=-np.inf,0,[]
    for step in range(601):
        states=layers(params,graph,3)
        if step in (0,50,150,300,600):
            with torch.no_grad():
                obj=physical(states)
                score,size=obj.score(cal)
                value=float(cal.metrics(score)["ndcg"].mean())
                log.append([step,value])
                if value>best:
                    best,best_step=value,step
                    best_obj=obj
        if step==600: break
        u,pos,neg=triples.draw(batch)
        half=batch//2
        neg[:half]=hard[u[:half],triples.rng.integers(hard.shape[1],size=half)]
        u,pos,neg=[torch.as_tensor(x,device=device,dtype=torch.long) for x in (u,pos,neg)]
        idx=torch.cat((pos,neg))
        q,i=transformed(states,u,idx)
        delta=sum((v*(z[:batch]-z[batch:])).sum(dim=1) for v,z in zip(q,i))
        with torch.no_grad(): reference=((tu[u]*(ti[pos]-ti[neg])).sum(dim=1)/2).sigmoid()
        loss=F.softplus(-delta).mean()+F.binary_cross_entropy_with_logits(delta/2,reference)
        reg=(params[u].square().sum()+params[idx+nu].square().sum())/(2*batch)
        opt.zero_grad(set_to_none=True)
        (loss+1e-4*reg).backward()
        opt.step()
    score,size=best_obj.score(sel)
    metrics=sel.metrics(score)
    ref=folder/f"ext-{rate}-fourqat.npz"
    tmp=ref.with_suffix(".pending.npz")
    best_obj.save(tmp)
    os.replace(tmp,ref)
    row=dict(name="four-depth-hard-distill",start=start,bytes=size,best_step=best_step,
             history=log,select=float(metrics["ndcg"].mean()),recall=float(metrics["recall"].mean()))
    target.write_text(json.dumps(row,indent=2)+"\n")
    print(name,seed,rate,"fourqat",best_step,row["select"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets",nargs="+",choices=CORPORA)
    parser.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS))
    parser.add_argument("--rates",nargs="+",type=int,default=[24,48])
    parser.add_argument("--device",choices=("cpu","cuda"),default="cuda")
    args=parser.parse_args()
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32=False
    for seed in args.seeds:
        for dataset in args.datasets:
            for rate in args.rates:
                run(dataset,seed,rate,args.device)
