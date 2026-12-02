"""Catalog-sized PQ codebooks for the follow-up to the 48-byte transfer reversal."""

import argparse
import json
import os

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
import torch

from catalog import score
from codec import HEADER,byte_view,from_bytes
from data import ART,FROZEN,SEEDS,check_frozen,manifest_text,model_dir
from deployment import Portable,vectors
from extended import compile_score
from inference import EXTERNAL,bounds
from nominate import digest
from ranking import Backbone,ROT
from records import RESULTS,csv_file


def pq_table(table,groups,unit,seed):
    scale=np.linalg.norm(table,axis=1,keepdims=True).astype("<f2") if unit else None
    x=table/np.maximum(scale.astype(np.float32),1e-10) if unit else table
    rng=np.random.default_rng(seed)
    sample=rng.choice(len(x),min(8192,len(x)),replace=False)
    codes=np.empty((len(x),groups),dtype=np.uint8);books=[]
    for j,columns in enumerate(np.array_split(np.arange(64),groups)):
        y=x[sample][:,columns].astype(float)
        if len(columns)==1:
            centers=np.quantile(y[:,0],(np.arange(256)+0.5)/256)[:,None]
        else:centers=y[rng.choice(len(y),256,replace=False)].copy()
        for _ in range(10):
            dist,idx=cKDTree(centers).query(y)
            n=np.bincount(idx,minlength=256)
            for k in range(y.shape[1]):
                centers[:,k]=np.bincount(idx,weights=y[:,k],minlength=256)/n.clip(1)
            ne=int((n==0).sum())
            if ne:centers[n==0]=y[np.argsort(dist,kind="stable")[-ne:]]
        cent=centers.astype("<f2")
        tree=cKDTree(cent.astype(float))
        codes[:,j]=tree.query(x[:,columns])[1]
        books.append(cent.tobytes())
    rows=np.hstack((byte_view(scale,"<f2"),codes)) if unit else codes
    return rows,b"".join(books)


def unpack(rows,book,groups,unit):
    offset=0;at=0;result=[]
    for g in groups:
        scale=from_bytes(rows[:,at:at+2],"<f2") if unit else 1.
        at+=2*int(unit)
        out=np.empty((len(rows),64),dtype=np.float32)
        for j,cols in enumerate(np.array_split(np.arange(64),g)):
            take=256*len(cols)
            cent=np.frombuffer(book,dtype="<f2",count=take,offset=offset).reshape(256,-1)
            out[:,cols]=cent[rows[:,at+j]].astype(np.float32)*scale
            offset+=2*take
        at+=g;result.append(out)
    assert offset==len(book) and at==rows.shape[1]
    return result


def material(q,i,rate,share,unit,rotate):
    channels=len(q);n=len(i[0]);chunks=(n+65534)//65535
    fixed=channels*32768*chunks
    available=(rate*n-fixed)//n-2*channels*int(unit)
    groups=[available] if channels==1 else [round(available*share),available-round(available*share)]
    assert min(groups)>0 and max(groups)<=64
    queries=[a@ROT if rotate else a for a in q]
    items=[a@ROT if rotate else a for a in i]
    qr=byte_view(np.stack(queries,axis=1),"<f4" if channels==1 else "<f2")
    codes=[];books=[]
    for j,(item,g) in enumerate(zip(items,groups)):
        row,cent=pq_table(item,g,unit,1481+j);codes.append(row);books.append(cent)
    return qr,np.hstack(codes),b"".join(books),groups


def packet(q,r,book,groups,unit,uid,ids):
    fields=(len(groups),groups[0],groups[1] if len(groups)==2 else 0,int(unit),len(book))
    return b"".join((HEADER.pack(b"LPQ1",len(ids),64,*fields),ids.astype("<u4").tobytes(),q[uid].tobytes(),book,r[ids].tobytes()))


def decode_packet(blob):
    magic,m,d,c,g,h,unit,nb=HEADER.unpack_from(blob);assert magic==b"LPQ1" and d==64
    ids=np.frombuffer(blob,"<u4",count=m,offset=16)
    off=16+4*m
    query=np.frombuffer(blob,"<f4" if c==1 else "<f2",count=c*64,offset=off).reshape(c,64)
    off+=query.nbytes
    book=blob[off:off+nb];rows=np.frombuffer(blob,np.uint8,offset=off+nb).reshape(m,-1)
    table=unpack(rows,book,[g] if c==1 else [g,h],bool(unit))
    return ids,sum(t.astype(float)@z.astype(float) for z,t in zip(query,table))


def run(name,seed,phase,device):
    depth,rate=1,48
    folder=model_dir(name,depth,seed)
    stage=FROZEN/f"catalog-pq-{name}-s{seed}.json"
    model=Backbone(name,depth,seed)
    parent=FROZEN/f"catalog-{name}-L1-s{seed}-{rate}.json"
    whole=json.loads(parent.read_text())
    def final_choices(choices):
        policy={family:("pq-"+family if choices[family]["select"]>whole["choices"][family+"-cap"]["select"] else "archive-"+family)
                for family in ("pool","layer")}
        one=[(whole["choices"]["one-cap"]["select"],"archive-one"),(choices["pool"]["select"],"pq-pool"),
             (choices["compiled"]["select"],"pq-compiled")]
        policy["one"]=max(one,key=lambda x:x[0])[1]
        return policy
    if phase=="fit" and stage.exists() and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")!="1":
        previous=json.loads(stage.read_text())
        if "portfolio" not in previous:
            previous.update(portfolio=final_choices(previous["choices"]),parent=digest(parent))
            stage.write_text(manifest_text(previous))
        return
    data=ART/name
    val=sparse.load_npz(data/"val.npz")
    fit=model.fit; n=fit.shape[1];chunks=(n+65534)//65535
    cap=n*(4+rate)+chunks*(16+256)
    def score_codes(qr,rows,book,groups,unit,ids,seen,label):
        q=from_bytes(qr,"<f4" if len(groups)==1 else "<f2").reshape(len(qr),len(groups),64)
        i=unpack(rows,book,groups,unit)
        used=0
        for start in range(0,n,65535):
            ix=np.arange(start,min(start+65535,n),dtype=np.uint32)
            blob=packet(qr,rows,book,groups,unit,ids[0],ix);used+=len(blob)
            parsed,wire=decode_packet(blob)
            np.testing.assert_array_equal(parsed,ix)
            np.testing.assert_allclose(wire,sum(v[ix].astype(float)@q[ids[0],j].astype(float) for j,v in enumerate(i)),atol=1e-10)
        assert used<=cap
        ndcg,recall=score([q[:,j] for j in range(len(groups))],i,ids,seen,label,device)
        return ndcg,recall,used
    if phase=="test":
        check_frozen(stage);record=json.loads(stage.read_text());assert record["parent"]==digest(parent)
        with np.load(data/"candidates-disjoint.npz") as z:ids=z["users"][:4096]
        truth=sparse.load_npz(data/"test.npz");out={"users":ids}
        for cls,choice in record["choices"].items():
            path=folder/choice["file"];assert digest(path)==choice["hash"]
            with np.load(path) as z:
                ndcg,recall,nb=score_codes(z["q"],z["rows"],z["book"].tobytes(),choice["groups"],choice["unit"],ids,fit+val,truth)
            assert nb==choice["bytes"];out[cls+"_ndcg"]=ndcg;out[cls+"_recall"]=recall
        np.savez_compressed(folder/"catalog-pq-test.npz",**out)
        return
    with np.load(data/"candidates-cal.npz") as z:ids=z["users"][:384]
    with np.load(data/"candidates-select.npz") as z:nom=z["users"]
    h=whole["choices"]["layer-exact"]["hash"]
    layer=Portable.load(folder/"packets"/(h+".npz"))
    q,i=vectors(layer.layout,layer.queries,layer.rows,layer.book)
    x,y=np.hstack(q),np.hstack(i)
    c,d,_=compile_score(x,y)
    # A balanced score factor is a pooled-source alternative to standard coordinates.
    a,b,_=compile_score(model.up,model.ip)
    teachers=[("pooled",[model.up],[model.ip]),("pooled-balanced",[a],[b]),("compiled",[c],[d])]
    if len(q)==2:teachers.append(("layer",q,i))
    else:raise ValueError("one-hop layer teacher should supply two channels")
    choices={};candidates=[]
    for label,queries,table in teachers:
        cls="pool" if label.startswith("pooled") else label
        for share in ((0.5,0.75) if len(queries)==2 else (1.,)):
            for unit in (False,True):
                for rot in (0,1):
                    qr,rows,book,g=material(queries,table,rate,share,unit,rot)
                    ndcg,_,nb=score_codes(qr,rows,book,g,unit,ids,fit,val)
                    candidate=dict(family=cls,teacher=label,groups=g,unit=unit,rotate=rot,share=share,
                                   bytes=nb,cal=float(ndcg.mean()))
                    candidates.append(candidate)
                    # Fit representation choices on calibration only. Cache this
                    # group's best and compare it on disjoint nomination users below.
                    if cls not in choices or candidate["cal"]>choices[cls]["cal"]:
                        path=folder/f"catalog-pq-{cls}.npz"
                        tmp=path.with_suffix(".pending.npz");np.savez(tmp,q=qr,rows=rows,book=np.frombuffer(book,np.uint8));os.replace(tmp,path)
                        choices[cls]=dict(candidate,file=path.name,hash=digest(path))
    for cls,candidate in choices.items():
        with np.load(folder/candidate["file"]) as z:
            metric=score_codes(z["q"],z["rows"],z["book"].tobytes(),candidate["groups"],candidate["unit"],nom,fit,val)[0]
        candidate["select"]=float(metric.mean())
    content=manifest_text(dict(dataset=name,seed=seed,rate=rate,parent_teacher=h,parent=digest(parent),cap=cap,portfolio=final_choices(choices),
                               choices=choices,all_candidates=candidates))
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
        if stage.read_text()!=content:raise ValueError("catalog PQ nomination mismatch")
    else:stage.write_text(content)
    print(name,seed,"full-catalog PQ",[(k,round(c["select"],5),c["bytes"]) for k,c in choices.items()],flush=True)


def analyze():
    rows=[];contrasts={}
    for name in EXTERNAL:
        data=[];one_data=[]
        for seed in SEEDS:
            folder=model_dir(name,1,seed)
            record=json.loads((FROZEN/f"catalog-pq-{name}-s{seed}.json").read_text())
            earlier=json.loads((FROZEN/f"catalog-{name}-L1-s{seed}-48.json").read_text())
            with np.load(folder/"catalog-pq-test.npz") as pq,np.load(folder/"catalog-reselected-48.npz") as old:
                np.testing.assert_array_equal(pq["users"],old["users"])
                result={}
                for f in ("pool","layer"):
                    use_pq=record["portfolio"][f]=="pq-"+f
                    result[f]=pq[f+"_ndcg"] if use_pq else old[f+"-cap_ndcg"]
                    rows.append(dict(dataset=name,seed=seed,family=f,pq_selected=use_pq,
                                     pq_bytes=record["choices"][f]["bytes"],pq_ndcg=pq[f+"_ndcg"].mean(),
                                     original_bytes=earlier["choices"][f+"-cap"]["bytes"],
                                     original_ndcg=old[f+"-cap_ndcg"].mean(),chosen_ndcg=result[f].mean()))
                data.append(result["layer"]-result["pool"])
                opts={"archive-one":old["one-cap_ndcg"],"pq-pool":pq["pool_ndcg"],"pq-compiled":pq["compiled_ndcg"]}
                single=opts[record["portfolio"]["one"]]
                one_data.append(result["layer"]-single)
        contrasts[(name,1,48,"pool")]=np.mean(data,axis=0)
        contrasts[(name,1,48,"one")]=np.mean(one_data,axis=0)
    csv_file(RESULTS/"catalog-pq.csv",rows)
    csv_file(RESULTS/"catalog-pq-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],rival=k[3],**v) for k,v in bounds(contrasts).items()])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("phase",choices=("fit","test","analyze"))
    p.add_argument("--datasets",nargs="+",choices=EXTERNAL,default=list(EXTERNAL));p.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS))
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu");a=p.parse_args();torch.set_num_threads(2)
    if a.phase=="analyze":analyze()
    else:
        for name in a.datasets:
            for seed in a.seeds:run(name,seed,a.phase,a.device)
