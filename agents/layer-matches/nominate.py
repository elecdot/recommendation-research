"""Freeze deployment bytes and family nominations without reading test rankings."""

import argparse
from hashlib import sha256
import json
import os

import numpy as np

from data import ART,CORPORA,FROZEN,manifest_text
from deployment import Portable,from_builder,vectors
from methods import Builder,Spec
from qat import adapted
from ranking import Backbone,View
from train import model_dir


def fingerprint(obj):
    h=sha256()
    for value in (bytes(obj.layout),obj.queries,obj.rows,obj.book):
        h.update(value)
    return h.hexdigest()


def digest(path):
    h=sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): h.update(block)
    return h.hexdigest()


def physical_scores(obj,view):
    """Score only the decoded bytes in float64, avoiding fast-kernel rounding at ties."""
    q,i=vectors(obj.layout,obj.queries[view.users],obj.rows,obj.book)
    total=np.zeros(view.ids.shape,dtype=np.float64)
    for query,item in zip(q,i):
        item=item.astype(np.float64)
        query=query.astype(np.float64)
        for begin in range(0,len(query),48):
            end=begin+48
            total[begin:end]+=np.einsum("ud,uid->ui",query[begin:end],item[view.ids[begin:end]],optimize=False)
    return total


def json_read(path):
    return json.loads(path.read_text())


def candidates(model,rate,full,include_post=True):
    folder=model_dir(model.name,model.depth,model.seed)
    build=Builder(model)
    pool=json_read(folder/f"search-{rate}.json")["finalists"]
    for tag, entries in (("ptq-pool",[c for c in pool if c["family"]=="fused"]),
                         ("ptq-single",[c for c in pool if c["spec"]["basis"]=="single"]),
                         ("ptq-original",[c for c in pool if c["tag"]=="original-fusion"]),
                         ("ptq-layer",[c for c in pool if c["family"]=="layer"]),
                         ("ptq-parity",[c for c in pool if c["spec"]["basis"]=="parity"]),
                         ("ptq-contrast",[c for c in pool if c["spec"]["basis"]=="contrast"])):
        c=max(entries,key=lambda x:x["select"])
        yield tag, ("pool" if c["family"]=="fused" else "layer"), from_builder(build,Spec(**c["spec"]),c["coeff"]), c
    for family in ("layer","fused"):
        modes=["bpr","distill","hard","hard-standard"]
        refinements=folder/f"refinement-{rate}.json"
        if full or refinements.exists():
            entry=json_read(refinements)[family]
            if entry["extended"]: modes.append("long-"+entry["mode"])
        for mode in modes:
            path=folder/f"qat-{rate}-{family}-{mode}.json"
            if not full and not path.exists(): continue
            c=json_read(path)
            basepath=folder/c["base"]
            replica=adapted(model,basepath)
            c=dict(c,adapted_file_sha256=digest(basepath))
            yield f"qat-{family}-{mode}", ("pool" if family=="fused" else "layer"), from_builder(Builder(replica),Spec(**c["spec"]),c["coeff"]), c
    ext=json_read(folder/f"extended-{rate}.json")["choices"]
    for key,c in ext.items():
        if key in ("pq","compiled"): continue
        family="layer" if key=="four" else ("pool" if "-pooled" in key else "compile")
        yield key,family,Portable.load(folder/f"ext-{rate}-{key}.npz"),c
    for key,src in (("nodepool","node"),("tagpool","tagpool"),("route-route","routing"),("route-refine","routing"),("route-detail","routing")):
        p=folder/f"{src}-{rate}.json"
        if not full and not p.exists(): continue
        c=json_read(p)["choices"][key]
        family="pool" if key in ("nodepool","tagpool") else ("layer" if c["detail_fraction"]>0 else "compile")
        yield key,family,Portable.load(folder/f"ext-{rate}-{key}.npz"),c
    if model.depth==3:
        path=folder/f"fourqat-{rate}.json"
        if full or path.exists():
            yield "fourqat","layer",Portable.load(folder/f"ext-{rate}-fourqat.npz"),json_read(path)
    exposure=folder/f"exposure-{rate}.json"
    if full or exposure.exists():
        for key,c in json_read(exposure)["choices"].items():
            family=("layer" if c["detail_fraction"]>0 else "compile") if key=="exposure" else "control"
            yield key,family,Portable.load(folder/f"ext-{rate}-{key}.npz"),c
    matched=folder/f"ext-{rate}-route-match-refine.npz"
    if matched.exists():
        c=json_read(folder/f"routing-{rate}.json")["choices"]["route-route"]
        for tag in ("refine","detail","shuffle"):
            yield f"matched-{tag}","control",Portable.load(folder/f"ext-{rate}-route-match-{tag}.npz"),c
    after=folder/f"postcompile-{rate}.json"
    if include_post and (full or after.exists()):
        for key,c in json_read(after)["choices"].items():
            yield key,"compile",Portable.load(folder/f"ext-{rate}-{key}.npz"),c


def nominate(name,depth,seed,rate,full=True,verify=False):
    model=Backbone(name,depth,seed)
    view=View(name,"select",256,model.groups)
    folder=model_dir(name,depth,seed)
    destination=(FROZEN if full else folder/"preview")
    final=destination/f"{name}-L{depth}-s{seed}-{rate}.json"
    version=digest(folder/f"postcompile-{rate}.json") if full else None
    if full and not verify and final.exists() and json_read(final).get("postcompile_file")==version:
        formatted=manifest_text(json_read(final))
        if final.read_text()!=formatted: final.write_text(formatted)
        return
    packdir=folder/"packets"
    packdir.mkdir(exist_ok=True)
    limit=16+256+256*(4+rate)
    methods={}
    qualities={}
    for key,family,obj,config in candidates(model,rate,full):
        h=fingerprint(obj)
        size=len(obj.block(view.users[0],view.ids[0]))
        assert size<=limit
        if h not in qualities:
            path=packdir/(h+".npz")
            if not path.exists():
                temp=path.with_suffix(".pending.npz")
                obj.save(temp)
                os.replace(temp,path)
            metric=view.metrics(physical_scores(obj,view))
            qualities[h]=[float(metric[k].mean()) for k in ("ndcg","recall")]
        ndcg,recall=qualities[h]
        true_single=obj.layout[0] in (1,2) or (obj.layout[0]==0 and obj.layout[2]==255)
        methods[key]=dict(family=family,hash=h,bytes=size,layout=list(obj.layout),one_query=true_single,
                          select=ndcg,recall=recall,recipe=config)
    def best(predicate):
        labels=[k for k,v in methods.items() if predicate(v)]
        return max(labels,key=lambda k:(methods[k]["select"],-methods[k]["bytes"]))
    names={}
    for cls in ("layer","pool"):
        names[cls]=best(lambda v:v["family"]==cls and v["bytes"]==limit)
        names[cls+"-cap"]=best(lambda v:v["family"]==cls)
    names["one"]=best(lambda v:v["one_query"] and v["family"]!="control" and v["bytes"]==limit)
    names["one-cap"]=best(lambda v:v["one_query"] and v["family"]!="control")
    names["pool-one"]=best(lambda v:v["one_query"] and v["family"]=="pool" and v["bytes"]==limit)
    names["compiled"]=best(lambda v:v["family"]=="compile" and v["bytes"]==limit)
    if full:
        assert json_read(folder/f"postcompile-{rate}.json")["teacher_hash"]==methods[names["layer"]]["hash"]
    datafolder=ART/name
    provenance={p:digest(datafolder/p) for p in ("data.json","roles.npy","fit.npz","val.npz","test.npz","candidates-select.npz","candidates-cal.npz")}
    for p in ("val-counts.npy","test-counts.npy"):
        if (datafolder/p).exists(): provenance[p]=digest(datafolder/p)
    result=dict(dataset=name,depth=depth,seed=seed,rate=rate,checkpoint=model.fingerprint,inputs=provenance,postcompile_file=version,
                primary=names,methods=methods)
    destination.mkdir(parents=True,exist_ok=True)
    content=manifest_text(result)
    if verify:
        if final.read_text()!=content: raise ValueError(f"regenerated nomination differs: {final}")
    else:
        temp=final.with_suffix(".pending.json");temp.write_text(content);os.replace(temp,final)
    print(name,depth,seed,rate,{k:(v,round(methods[v]["select"],5)) for k,v in names.items()},flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--rates",type=int,nargs="+",default=[24,48])
    parser.add_argument("--preview",action="store_true")
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    for rate in args.rates: nominate(args.dataset,args.depth,args.seed,rate,not args.preview,args.verify)
