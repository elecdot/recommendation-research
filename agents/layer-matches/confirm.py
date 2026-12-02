"""Evaluate previously frozen bytes on a held-out user cohort."""

import argparse
from hashlib import sha256
import json
import os

import numpy as np

from data import ART,CORPORA,FROZEN,check_frozen
from deployment import Portable,score_block
from nominate import digest,fingerprint,physical_scores
from ranking import Backbone,View,dot_at
from train import model_dir


def apply_limit(view,limit):
    if limit:
        for key in ("users","cloud","ids","truth","counts","inv_ideal","groups"):
            setattr(view,key,getattr(view,key)[:limit])
    return view


def confirm(name,depth,seed,rate,part,size):
    model=Backbone(name,depth,seed)
    folder=model_dir(name,depth,seed)
    manifest=(FROZEN if part=="test" else folder/"preview")/f"{name}-L{depth}-s{seed}-{rate}.json"
    if part=="test":
        check_frozen(manifest)
    info=json.loads(manifest.read_text())
    assert info["checkpoint"]==model.fingerprint
    for path,h in info["inputs"].items():
        if digest(ART/name/path)!=h: raise ValueError(path)
    out=folder/f"score-{part}-{size}-{rate}.npz"
    evidence=folder/f"score-{part}-{size}-{rate}.json"
    label_path=ART/name/("test.npz" if part=="test" else "val.npz")
    candidate_hash=digest(ART/name/f"candidates-{part}.npz")
    label_hash=digest(label_path)
    if out.exists() and evidence.exists():
        previous=json.loads(evidence.read_text())
        if (previous["manifest"]==digest(manifest) and previous["outputs_sha256"]==digest(out)
                and previous["candidate_file"]==candidate_hash and previous.get("labels_file")==label_hash):
            return
    view=apply_limit(View(name,part,size,model.groups),4096 if size>256 else None)
    ref=dot_at(model.up[view.users],model.ip,view.ids)
    ref_order=np.argsort(-ref,axis=1,kind="stable")
    ref_top=np.take_along_axis(view.ids,ref_order[:,:10],axis=1)
    margin=np.take_along_axis(ref,ref_order[:,9:11],axis=1)
    contrast=np.linalg.norm(model.ud,axis=1)/np.maximum(np.linalg.norm(model.up,axis=1),1e-9)
    contrast_cuts=np.quantile(contrast[np.diff(model.fit.indptr)>0],[1/3,2/3])
    output=dict(users=view.users,groups=view.groups,positives=view.counts,covered=view.truth.sum(axis=1),
                contrast=contrast[view.users],contrast_group=np.searchsorted(contrast_cuts,contrast[view.users]),
                cutoff_margin=margin[:,0]-margin[:,1])
    def record(tag,values):
        for k in ("ndcg","recall","hits"):
            output[tag+"__"+k]=values[k].astype(np.float32)
        output[tag+"__overlap"]=np.mean(np.any(values["top"][:,:,None]==ref_top[:,None,:],axis=2),axis=1).astype(np.float32)
    record("float",view.metrics(ref))
    record("cloud",view.metrics(-np.argsort(view.cloud,axis=1)))
    primaries=info["primary"]
    hashes={info["methods"][v]["hash"] for v in primaries.values()}
    use={k:v for k,v in info["methods"].items() if size==256 or v["hash"] in hashes}
    seen, audit={},{}
    for tag,c in use.items():
        h=c["hash"]
        if h in seen: continue
        obj=Portable.load(folder/"packets"/(h+".npz"))
        if fingerprint(obj)!=h: raise ValueError("packed model hash")
        score=physical_scores(obj,view)
        stats=view.metrics(score)
        record(h,stats)
        seen[h]=tag
        stream=sha256()
        audited=0
        # Hash every issued block of a primary contender. Independently decode a
        # systematic sample, including its exact order at the cutoff.
        for r in (range(len(view.users)) if h in hashes else range(0,len(view.users),257)):
            payload=obj.block(view.users[r],view.ids[r])
            stream.update(payload)
            if r%257==0:
                ids,wire_scores=score_block(payload)
                np.testing.assert_array_equal(ids,view.ids[r])
                np.testing.assert_allclose(wire_scores,score[r],rtol=1e-10,atol=1e-10)
                top=ids[np.argsort(-wire_scores,kind="stable")[:10]]
                np.testing.assert_array_equal(top,stats["top"][r])
                audited+=1
        if h in hashes:
            output[h+"__top"]=stats["top"].astype(np.int32)
        audit[h]=dict(bytes=len(payload),decoded_blocks=audited,stream_sha256=stream.hexdigest(),
                      hashed_blocks=len(view.users) if h in hashes else audited)
    tmp=out.with_suffix(".pending.npz")
    np.savez_compressed(tmp,**output)
    os.replace(tmp,out)
    proof=dict(manifest=digest(manifest),users=len(view.users),inventory=size,rate=rate,part=part,
               outputs_sha256=digest(out),candidate_file=candidate_hash,labels_file=label_hash,
               roles={k:info["methods"][v]["hash"] for k,v in primaries.items()},
               methods={k:v["hash"] for k,v in use.items()},payloads=audit)
    temp=evidence.with_suffix(".tmp")
    temp.write_text(json.dumps(proof,indent=2)+"\n");os.replace(temp,evidence)
    print(name,depth,seed,rate,part,size,len(view.users),len(audit),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--part",choices=("select","test"),default="test")
    parser.add_argument("--sizes",nargs="+",type=int,default=[256,1024])
    parser.add_argument("--rates",nargs="+",type=int,default=[24,48])
    args=parser.parse_args()
    for size in args.sizes:
        for rate in args.rates: confirm(args.dataset,args.depth,args.seed,rate,args.part,size)
