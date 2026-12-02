"""Re-nominate item tables when the local user state has the same row budget."""

import argparse
import json
import os

import numpy as np

from codec import BY_RATE, DIM, HEADER, KINDS, byte_view, decode, encode, from_bytes, pack_indices, row_bytes, unpack_indices
from data import CORPORA,FROZEN,check_frozen,manifest_text
from deployment import Portable,shape_for,vectors
from nominate import digest,fingerprint
from ranking import Backbone,View
from train import model_dir


def dimensions(layout):
    mode,a,b,_=layout
    if mode==3: return 4,a
    if mode==1: return 1,a
    return (2 if mode in (0,4) and b!=255 else 1),64


def query_formats(layout,rate):
    channels,dim=dimensions(layout)
    if channels==4: return [254 if dim==32 else 255]
    return [KINDS.index(k) for k in BY_RATE[rate//channels]]


def compress(obj,kind):
    queries,_=vectors(obj.layout,obj.queries,obj.rows[:1],obj.book)
    parts=[]
    for q in queries:
        if kind>=254:
            dtype="<f2" if kind==254 else "<f4"
            scale=np.mean(abs(q),axis=1,keepdims=True)
            parts.append(np.hstack((byte_view(scale,dtype),pack_indices(q>=0,1))))
        else:
            padded=np.pad(q,((0,0),(0,64-q.shape[1])))
            parts.append(encode(padded,KINDS[kind]))
    return np.hstack(parts)


def query_decode(layout,kind,rows):
    channels,dim=dimensions(layout)
    qs=[]
    for part in np.hsplit(rows,channels):
        if kind>=254:
            nb=2 if kind==254 else 4
            scale=from_bytes(part[:,:nb],"<f2" if nb==2 else "<f4")
            qs.append(np.where(unpack_indices(part[:,nb:],1),scale,-scale))
        else:
            qs.append(decode(part,KINDS[kind])[:,:dim])
    return qs


def block(obj,kind,rows,user,ids):
    fields=(*obj.layout, (kind<<24)|len(obj.book))
    return b"".join([HEADER.pack(b"LMQ1",len(ids),DIM,*fields),np.asarray(ids,dtype="<u4").tobytes(),
                     rows[user].tobytes(),obj.book,obj.rows[ids].tobytes()])


def score_compact_block(blob):
    magic,count,d,mode,a,b,stages,tag=HEADER.unpack_from(blob)
    assert magic==b"LMQ1" and d==DIM
    layout=(mode,a,b,stages);kind=tag>>24;booksize=tag&((1<<24)-1)
    channels,dim=dimensions(layout)
    width=(dim//8+(2 if kind==254 else 4)) if kind>=254 else row_bytes(KINDS[kind])
    nq,ir,nb=shape_for(layout)
    assert nb==booksize and len(blob)==16+count*(4+ir)+channels*width+nb
    ids=np.frombuffer(blob,"<u4",count=count,offset=16)
    offset=16+count*4
    raw=np.frombuffer(blob,np.uint8,count=channels*width,offset=offset)[None,:];offset+=channels*width
    book=blob[offset:offset+nb];offset+=nb
    items=np.frombuffer(blob,np.uint8,offset=offset).reshape(count,ir)
    qs=query_decode(layout,kind,raw)
    _,it=vectors(layout,np.zeros((1,nq),np.uint8),items,book)
    return ids,sum(table.astype(float)@q[0].astype(float) for q,table in zip(qs,it))


def scoring(obj,kind,rows,view):
    qs=query_decode(obj.layout,kind,rows[view.users])
    _,tables=vectors(obj.layout,obj.queries[:1],obj.rows,obj.book)
    out=np.zeros(view.ids.shape,dtype=np.float64)
    for q,i in zip(qs,tables):
        db=i.astype(float)
        for start in range(0,len(q),64):
            sl=slice(start,start+64)
            out[sl]+=np.einsum("ud,uid->ui",q[sl].astype(float),db[view.ids[sl]],optimize=False)
    row=len(qs[0])//2
    packet=block(obj,kind,rows,view.users[row],view.ids[row])
    ids,scores=score_compact_block(packet)
    np.testing.assert_array_equal(ids,view.ids[row]);np.testing.assert_allclose(scores,out[row],rtol=1e-10,atol=1e-10)
    return view.metrics(out),len(packet)


def run(name,depth,seed,rate,phase):
    folder=model_dir(name,depth,seed)
    source=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
    record=json.loads(source.read_text())
    manifest=FROZEN/f"profile-{name}-L{depth}-s{seed}-{rate}.json"
    if phase=="fit" and os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")!="1" and manifest.exists():
        existing=json.loads(manifest.read_text())
        if existing["parent"]==digest(source):
            formatted=manifest_text(existing)
            if manifest.read_text()!=formatted:manifest.write_text(formatted)
            return
    model=Backbone(name,depth,seed)
    view=View(name,"select" if phase=="fit" else "test",256,model.groups)
    if phase=="fit":
        best={};evaluated={}
        for label,c in record["methods"].items():
            f=c["family"]
            if f=="control": continue
            h=c["hash"];obj=Portable.load(folder/"packets"/(h+".npz"))
            assert fingerprint(obj)==h
            for kind in query_formats(obj.layout,rate):
                key=h,kind
                if key not in evaluated:
                    rows=compress(obj,kind)
                    metrics,size=scoring(obj,kind,rows,view)
                    evaluated[key]=(float(metrics["ndcg"].mean()),size)
                quality,size=evaluated[key]
                if size!=16+rate+256*(4+rate): continue
                if f not in best or quality>best[f]["select"]:
                    best[f]=dict(label=label,hash=h,query_kind=kind,bytes=size,select=quality)
        content=manifest_text(dict(parent=digest(source),choices=best))
        if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
            if manifest.read_text()!=content: raise ValueError("compact profile nomination mismatch")
        else: manifest.write_text(content)
    else:
        check_frozen(manifest)
        rec=json.loads(manifest.read_text());assert rec["parent"]==digest(source)
        result=dict(users=view.users)
        for f,c in rec["choices"].items():
            obj=Portable.load(folder/"packets"/(c["hash"]+".npz"));assert fingerprint(obj)==c["hash"]
            k=c["query_kind"];rows=compress(obj,k);metrics,size=scoring(obj,k,rows,view)
            assert size==c["bytes"]
            for metric in ("ndcg","recall"): result[f+"_"+metric]=metrics[metric]
        np.savez_compressed(folder/f"profile-{rate}.npz",**result)
    print(name,depth,seed,rate,"profile",phase,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=CORPORA);p.add_argument("depth",type=int);p.add_argument("seed",type=int)
    p.add_argument("--phase",choices=("fit","test"),default="fit")
    a=p.parse_args()
    for rate in (24,48): run(a.dataset,a.depth,a.seed,rate,a.phase)
