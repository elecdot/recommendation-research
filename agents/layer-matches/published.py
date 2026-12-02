"""Matched-width sensitivity using the authors' pinned BiGeaR++ training code."""

import argparse
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import sys
import types
from urllib.request import urlopen

import numpy as np
from scipy import sparse
import torch

from codec import BY_RATE,KINDS,Table,byte_view,pack_indices
from compact_profile import scoring
from data import ART,CORPORA,HERE,SEEDS,role_users
from deployment import Portable,f8_bytes
from nominate import digest,fingerprint,physical_scores
import nativecode
from ranking import View,dot_at
from train import Triples,model_dir,torch_graph,validate


REVISION="5730af066d183486066029b25c1df1c6958f83b0"
SOURCE_HASH="a510ec0fb92478aa9e041930d05eee029b53884b74e90aba4cbb91276e89d553"
URL=f"https://raw.githubusercontent.com/QueYork/BiGeaR-SS/{REVISION}/src/model.py"


def published_module(args,device):
    cached=ART/"references"/f"bigear-{REVISION}.py"
    if not cached.exists():
        supplied=os.environ.get("LAYER_MATCHES_BIGEAR_MODEL")
        if supplied:
            raw=Path(supplied).read_bytes()
        else:
            with urlopen(URL,timeout=60) as response: raw=response.read()
        if sha256(raw).hexdigest()!=SOURCE_HASH: raise ValueError("BiGeaR++ source digest")
        cached.parent.mkdir(exist_ok=True);cached.write_bytes(raw)
    if digest(cached)!=SOURCE_HASH: raise ValueError("BiGeaR++ source digest")
    pkg=types.ModuleType("src"); pkg.__path__=[]
    board=types.ModuleType("src.powerboard"); data=types.ModuleType("src.data_loader")
    data.LoadData=object
    board.args=args; board.DEVICE=torch.device(device);board.norm_a=1.;board.cprint=lambda *args:None
    pkg.powerboard=board;pkg.data_loader=data
    sys.modules.update({"src":pkg,"src.powerboard":board,"src.data_loader":data})
    spec=importlib.util.spec_from_file_location("author_bigear",cached)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def samples(triples,batch,nneg,device):
    u,p,first=triples.draw(batch)
    n=triples.rng.integers(triples.fit.shape[1],size=(batch,nneg))
    n[:,0]=first
    row,col=np.indices(n.shape)
    row,col=row.ravel(),col.ravel()
    while len(row):
        keys=u[row]*np.int64(triples.fit.shape[1])+n[row,col]
        invalid=triples.keys[np.searchsorted(triples.keys,keys)]==keys
        row,col=row[invalid],col[invalid]
        n[row,col]=triples.rng.integers(triples.fit.shape[1],size=len(row))
    return [torch.as_tensor(x,dtype=torch.long,device=device) for x in (u,p,n)]


def gathered_id(student,users,u,item):
    """Gather before dotting, algebraically identical to src/model.py::_ID_loss."""
    n=student.num_layers+1
    u=u[users].reshape(len(users),n,student.dim)
    item=item.reshape(len(item),n,student.dim)
    result=[]
    for j in range(n):
        part=0
        for ids,weights in ((student.pos_rank_tch,student.id_weightR),(student.hard_rank_tch,student.id_weightN)):
            ix=ids[users,:,j].long()
            score=(u[:,j,None,:]*item[ix,j]).sum(dim=2)
            part=part+(torch.nn.functional.softplus(-score)*weights).mean()
        result.append(part)
    return torch.stack(result)


def selected_mix(user_table, item_table, users, negative, pos, amplitude):
    """The released hop-wise argmax is detached; only its selected mixture needs a tape."""
    batch,levels=len(users),user_table.shape[1]
    l=torch.arange(levels,device=users.device)[None,:]
    row=torch.arange(batch,device=users.device)[:,None]
    with torch.no_grad():
        items=item_table[negative]
        weight=torch.rand_like(items)*amplitude
        mixed=weight*item_table[pos,None]+(1-weight)*items
        chosen=(user_table[users,None]*mixed).sum(dim=-1).argmax(dim=1)
        selected=negative.gather(1,chosen)
        prefix=weight[row,chosen,l]
    return prefix*item_table[pos]+(1-prefix)*item_table[selected,l]


@torch.no_grad()
def teacher_ranks(teacher,fit,R,N):
    u,i=teacher.aggregate_embed()
    positive=[];hard=[]
    for start in range(0,len(u),96):
        pos=[];difficult=[]
        rr,cc=fit[start:start+96].nonzero()
        for l in range(u.shape[1]):
            scores=u[start:start+96,l]@i[:,l].T
            pos.append(scores.topk(R,dim=1).indices.int())
            scores[rr,cc]=-torch.inf
            difficult.append(scores.topk(N,dim=1).indices.int())
        positive.append(torch.stack(pos,dim=2));hard.append(torch.stack(difficult,dim=2))
    return torch.cat(positive),torch.cat(hard)


def native_tables(user,item):
    """Fold the deterministic published depth coefficient into the physical scale."""
    depth=user.shape[1]-1
    qraw=[];iraw=[];floatq=[]
    for j in range(depth+1):
        w=(j+1)/(depth+1)
        for vec,dest in ((user[:,j],qraw),(item[:,j],iraw)):
            scale=np.mean(abs(vec),axis=1,keepdims=True)*w
            dest.append(np.hstack((byte_view(scale,"<f4"),pack_indices(vec>=0,1))))
        floatq.append(user[:,j]*w)
    userbits=np.hstack(qraw);items=np.hstack(iraw)
    fq=np.stack(floatq,axis=1)
    if depth==1:
        layout=(0,KINDS.index("rb1"),KINDS.index("rb1"),1);qkind=KINDS.index("rb1")
        query=byte_view(fq,"<f2")
    else:
        layout=(3,64,0,1);qkind=255
        query=f8_bytes(fq).reshape(len(fq),-1)
    return Portable(layout,query,items),qkind,userbits


def train_reference(name,depth,seed,device,dim=64):
    rate=(4+dim//8)*(depth+1);folder=model_dir(name,depth,seed,dim)
    out=folder/"published.json"
    if out.exists() and (depth!=2 or json.loads(out.read_text()).get("pooled_best_hash")):return
    fit=sparse.load_npz(ART/name/"fit.npz");nu,ni=fit.shape
    degree=np.diff(fit.indptr)
    groups=np.searchsorted(np.quantile(degree[degree>0],[1/3,2/3]),degree).astype(np.int32)
    backbone_hash=json.loads((folder/"train.json").read_text())["base_hash"]
    graph=torch_graph(fit,device)
    class Adapter:
        def get_num_users(self):return nu
        def get_num_items(self):return ni
        def load_sparse_graph(self):return graph
    # Width and depth match the two canonical packet rates. Negative counts
    # and regularization follow the release commands on their named corpora.
    teacher_j,student_j,lr,reg,mix={
        "lastfm":(8,8,0.001,1e-4,1.), "gowalla":(36,4,0.001,5e-5,1.),
        "yelp2018":(48,20,0.0005,1e-4,1.),"amazon-book":(48,2,0.0005,1e-6,0.01)
    }[name]
    a=types.SimpleNamespace(dim=dim,layers=depth,bpr_neg_num=4,neg_ratio=teacher_j,compute_rank=1,
                            R=100,N=25,lmd2=0.1,reg=mix)
    source=published_module(a,device)
    torch.manual_seed(seed)
    if depth==2:
        class Teacher(source.BiGeaR_tch):
            def negative_synthesizing(self,u,i,ids,neg,p):
                return selected_mix(u,i,ids,neg,p,1.)
        teacher=Teacher(Adapter()).to(device)
    else:
        teacher=source.BiGeaR_tch(Adapter()).to(device)
    baseline=np.load(folder/"base.npy")
    assert sha256(baseline.tobytes()).hexdigest()==backbone_hash
    base=torch.as_tensor(baseline,device=device)
    with torch.no_grad():
        teacher.user_embed.weight.copy_(base[:nu]);teacher.item_embed.weight.copy_(base[nu:])
    val=sparse.load_npz(ART/name/"val.npz")
    stop=role_users(name,"stop",val,768)
    sampler=Triples(fit,seed+188)
    batch=2048 if depth==2 else 512
    opt=torch.optim.Adam(teacher.parameters(),lr=lr)
    tlog=[];best=-np.inf
    tpoints=(0,100,250,500,900,1500,2500,4000,6000) if depth==2 else (0,100,250,500,900,1500)
    for step in range(tpoints[-1]+1):
        if step in tpoints:
            with torch.no_grad():
                u,i=teacher.aggregate_embed()
                quality=validate(torch.cat((teacher.pooling(u),teacher.pooling(i))),fit,val,stop)
            tlog.append([step,quality])
            print(name,depth,dim,seed,"reference teacher",step,round(quality,5),flush=True)
            if quality>best:
                best,tbest=quality,step
                tstate={k:v.detach().cpu().clone() for k,v in teacher.state_dict().items()}
            plateau=(tbest<tlog[-2][0] if depth==2 and len(tlog)>=3 else step-tbest>=900)
            if step>=900 and plateau:break
        if step==tpoints[-1]:break
        u,p,n=samples(sampler,batch,4*teacher_j,device)
        loss,l2=teacher.loss(u,p,n);opt.zero_grad(set_to_none=True);(loss+reg*l2).backward();opt.step()
    teacher.load_state_dict(tstate)
    pos,hard=teacher_ranks(teacher,fit,a.R,a.N)
    a.neg_ratio=student_j
    class Student(source.BiGeaR):
        def get_tch_rank(self):
            with torch.no_grad():
                self.user_embed_std.weight.copy_(tstate["user_embed.weight"])
                self.item_embed_std.weight.copy_(tstate["item_embed.weight"])
            return pos,None,hard
        _ID_loss=gathered_id
        def negative_synthesizing(self,u,i,ids,neg,p):
            if depth==2:return selected_mix(u,i,ids,neg,p,mix)
            return super().negative_synthesizing(u,i,ids,neg,p)
    student=Student(Adapter()).to(device)
    if depth==2:
        # Identical random mixtures and selected-index gradients to the source implementation.
        tiny_u=torch.randn(4,depth+1,dim,device=device,requires_grad=True)
        tiny_i=torch.randn(17,depth+1,dim,device=device,requires_grad=True)
        uid=torch.arange(4,device=device); p=torch.arange(3,7,device=device)
        neg=torch.arange(12,device=device).reshape(4,3)
        with torch.random.fork_rng(devices=[torch.cuda.current_device()] if device=="cuda" else []):
            for original,owner,scale in ((source.BiGeaR_tch.negative_synthesizing,teacher,1.),
                                         (source.BiGeaR.negative_synthesizing,student,mix)):
                torch.manual_seed(511);before=original(owner,tiny_u,tiny_i,uid,neg,p)
                torch.manual_seed(511);after=selected_mix(tiny_u,tiny_i,uid,neg,p,scale)
                torch.testing.assert_close(before,after)
                g0=torch.autograd.grad((before*tiny_u).sum(),(tiny_u,tiny_i))
                g1=torch.autograd.grad((after*tiny_u).sum(),(tiny_u,tiny_i))
                for old,new in zip(g0,g1):torch.testing.assert_close(old,new,rtol=3e-5,atol=2e-6)
    # Check the optimized rank loss and gradients against the published dense implementation.
    example=torch.tensor([0,1],device=device)
    eu=torch.randn(3,(depth+1)*dim,device=device,requires_grad=True)
    ei=torch.randn(ni,(depth+1)*dim,device=device,requires_grad=True)
    orig=source.BiGeaR._ID_loss(student,example,eu,ei)
    fast=gathered_id(student,example,eu,ei)
    torch.testing.assert_close(orig,fast,rtol=2e-5,atol=2e-6)
    oldgrad=torch.autograd.grad(orig.sum(),(eu,ei));newgrad=torch.autograd.grad(fast.sum(),(eu,ei))
    for x,y in zip(oldgrad,newgrad):torch.testing.assert_close(x,y,rtol=3e-5,atol=2e-6)
    del eu,ei,oldgrad,newgrad,teacher,base
    opt=torch.optim.Adam(student.parameters(),lr=lr)
    cal,sel=[View(name,s,256,groups) for s in ("cal","select")]
    slog=[];best=-np.inf;poolbest=-np.inf;poolstep=0;pooltrace=[]
    spoints=(0,100,250,500,900,1500,2400,4000,6000,8500) if depth==2 else (0,100,250,500,900,1500,2400)
    for step in range(spoints[-1]+1):
        if step in spoints:
            with torch.no_grad():
                fu,fi,_,_=student.aggregate_embed_std()
                user,item=fu.cpu().numpy(),fi.cpu().numpy()
                if depth==2:
                    metric,_=nativecode.evaluate(nativecode.natives(user),nativecode.natives(item),dim,depth+1,0,cal)
                    step_best=-np.inf
                    for w in (np.ones(3),np.arange(1,4)):
                        w=w.astype(np.float32)/w.sum()
                        pu=np.einsum("uld,l->ud",user,w);pi=np.einsum("ild,l->id",item,w)
                        for pmode in (1,2):
                            pq=nativecode.fused(pu,pmode,rate);piq=nativecode.fused(pi,pmode,rate)
                            v,_=nativecode.evaluate(pq,piq,dim,3,pmode,cal)
                            value=float(v["ndcg"].mean());step_best=max(step_best,value)
                            if value>poolbest:
                                poolbest,poolstep=value,step
                                best_pool=(pmode,w.tolist(),pq,piq)
                    pooltrace.append([step,step_best])
                else:
                    obj,qkind,qbits=native_tables(user,item)
                    metric,_=scoring(obj,qkind,qbits,cal)
                quality=float(metric["ndcg"].mean())
            slog.append([step,quality])
            print(name,depth,dim,seed,"reference student",step,round(quality,5),flush=True)
            if quality>best:
                best,sbest=quality,step
                best_u,best_i=user.copy(),item.copy()
            plateau=(max(sbest,poolstep)<slog[-2][0] if depth==2 and len(slog)>=3 else step-sbest>=900)
            if step>=900 and plateau:break
        if step==spoints[-1]:break
        u,p,n=samples(sampler,batch,student_j,device)
        loss,ids,l2=student.loss(u,p,n)
        opt.zero_grad(set_to_none=True);(loss+ids.mean()+reg*l2).backward();opt.step()
    if depth==2:
        qb,ib=nativecode.natives(best_u),nativecode.natives(best_i)
        native,size=nativecode.evaluate(qb,ib,dim,3,0,sel)
        direct=folder/"published-native.npz";np.savez(direct,query=qb,items=ib)
        # The source model's weighted binary tensors supply a separate score check.
        def official_rows(states):
            with torch.no_grad():
                parts=[(student.quant_layer(torch.as_tensor(states[:,j].copy(),device=device))*student.lambdas[j]).cpu().numpy()
                       for j in range(3)]
            return np.hstack(parts)
        qref,iref=official_rows(best_u),official_rows(best_i)
        rid=sel.ids[0];uid=sel.users[0]
        native_score=sum(i.astype(float)@u[0].astype(float) for u,i in zip(
            nativecode.decode(qb[uid:uid+1],dim,3,0),nativecode.decode(ib[rid],dim,3,0)))
        np.testing.assert_allclose(native_score,iref[rid]@qref[uid],rtol=2e-5,atol=2e-5)
        ref_top=sel.metrics(dot_at(qref[sel.users],iref,sel.ids))["top"]
        rank_changes=int(np.any(ref_top!=native["top"],axis=1).sum())
        partial_zeros=sum(int(((x==0)&(np.abs(x).sum(axis=2,keepdims=True)>0)).sum()) for x in (best_u,best_i))
        options=[]
        for w in (np.ones(3),np.arange(1,4)):
            w=w.astype(np.float32)/w.sum()
            pu=np.einsum("uld,l->ud",best_u,w);pi=np.einsum("ild,l->id",best_i,w)
            for mode in (1,2):
                q=nativecode.fused(pu,mode,rate);i=nativecode.fused(pi,mode,rate)
                result,_=nativecode.evaluate(q,i,dim,3,mode,cal)
                options.append((float(result["ndcg"].mean()),mode,w.tolist(),q,i))
        _,mode,weights,pq,pi=max(options,key=lambda x:x[0])
        pm,psize=nativecode.evaluate(pq,pi,dim,3,mode,sel)
        assert size==psize==16+rate+256*(4+rate)
        pooled_file=folder/"published-fused.npz";np.savez(pooled_file,query=pq,items=pi)
        pmode,pweights,pq,pi=best_pool
        pbest,_=nativecode.evaluate(pq,pi,dim,3,pmode,sel)
        best_file=folder/"published-fused-best.npz";np.savez(best_file,query=pq,items=pi)
        rec=dict(dataset=name,depth=depth,dim=dim,rate=rate,seed=seed,revision=REVISION,source_sha256=SOURCE_HASH,
                 teacher_negative=teacher_j,student_negative=student_j,teacher_step=tbest,student_step=sbest,
                 teacher_trace=tlog,student_trace=slog,teacher_warm_start=backbone_hash,batch=batch,lr=lr,
                 reg=reg,mix=mix,bytes=size,native_select=float(native["ndcg"].mean()),pooled_select=float(pm["ndcg"].mean()),
                 pooled_mode=mode,pooled_weights=weights,native_hash=digest(direct),pooled_hash=digest(pooled_file),
                 reference_top_order_changes=rank_changes,zero_coordinates_in_nonzero_rows=partial_zeros,
                 pooled_best_hash=digest(best_file),pooled_best_mode=pmode,pooled_best_weights=pweights,
                 pooled_best_step=poolstep,pooled_best_select=float(pbest["ndcg"].mean()),pooled_trace=pooltrace)
        temp=out.with_suffix(".tmp");temp.write_text(json.dumps(rec,indent=2)+"\n");os.replace(temp,out)
        print(name,depth,dim,seed,"published",rec["native_select"],rec["pooled_select"],flush=True)
        return
    obj,qkind,qbits=native_tables(best_u,best_i)
    obj.save(folder/"published-high.npz");np.save(folder/"published-query.npy",qbits)
    native,size=scoring(obj,qkind,qbits,sel)
    mixed=sel.metrics(physical_scores(obj,sel))
    # On identical trained weights, allocate both sides' native bytes to
    # encoding a single layer mixture. Select the codec only on calibration users.
    pool=[]
    for weights in (np.ones(depth+1),np.arange(1,depth+2)):
        weights=weights.astype(np.float32)/weights.sum()
        pu=np.einsum("uld,l->ud",best_u,weights);pi=np.einsum("ild,l->id",best_i,weights)
        for kind in BY_RATE[rate]:
            table=Table.build(pi,kind);ub=Table.build(pu,kind).rows
            value=Portable((0,KINDS.index(kind),255,1),byte_view(pu,"<f4"),table.rows)
            score,_=scoring(value,KINDS.index(kind),ub,cal)
            pool.append((float(score["ndcg"].mean()),value,KINDS.index(kind),ub,kind,weights.tolist()))
    _,pooled,pk,pq,kind,weights=max(pool,key=lambda v:v[0])
    pooled.save(folder/"published-pool.npz");np.save(folder/"published-pool-query.npy",pq)
    pm,psize=scoring(pooled,pk,pq,sel)
    assert psize==size==16+rate+256*(4+rate)
    record=dict(dataset=name,depth=depth,rate=rate,seed=seed,source_sha256=SOURCE_HASH,revision=REVISION,
                teacher_negative=teacher_j,student_negative=student_j,teacher_step=tbest,student_step=sbest,
                teacher_trace=tlog,student_trace=slog,teacher_warm_start=backbone_hash,batch=batch,lr=lr,
                reg=reg,mix=mix,native_kind=qkind,native_bytes=size,native_select=float(native["ndcg"].mean()),
                mixed_select=float(mixed["ndcg"].mean()),pooled_select=float(pm["ndcg"].mean()),
                pooled_codec=kind,pooled_kind=pk,pooled_weights=weights,high_hash=fingerprint(obj),
                pooled_hash=fingerprint(pooled),native_query_sha=digest(folder/"published-query.npy"),
                pooled_query_sha=digest(folder/"published-pool-query.npy"))
    tmp=out.with_suffix(".tmp");tmp.write_text(json.dumps(record,indent=2)+"\n");os.replace(tmp,out)
    print(name,depth,seed,"published",tbest,sbest,record["native_select"],record["pooled_select"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("datasets",nargs="+",choices=CORPORA);p.add_argument("--depths",nargs="+",type=int,default=[1,3])
    p.add_argument("--seeds",nargs="+",type=int,default=[2020]);p.add_argument("--device",choices=("cpu","cuda"),default="cuda")
    p.add_argument("--dims",nargs="+",type=int,default=[64])
    args=p.parse_args()
    torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False
    for seed in args.seeds:
        for depth in args.depths:
            for dim in args.dims:
                if (depth==2 and dim not in (32,96)) or (depth!=2 and dim!=64):
                    p.error("use widths 32/96 for two hops or 64 for one/three")
                for dataset in args.datasets:train_reference(dataset,depth,seed,args.device,dim)
