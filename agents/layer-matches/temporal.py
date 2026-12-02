"""Transfer a development-derived PTQ menu to a forward shopping interval."""

import argparse
import json
import os

import numpy as np

from codec import BY_RATE
from data import ART,FROZEN,SEEDS,check_frozen
from deployment import Portable,from_builder,low_rank_code
from extended import binary_single,compile_score,factor_teachers
from methods import Builder,Spec,tune
from nominate import digest,fingerprint,physical_scores
from ranking import Backbone,DISCOUNTS,ROT,View
from temporal_data import NAME
from train import model_dir


def view_for(model,part):
    v=View(NAME,part,256,model.groups)
    v.counts=np.load(ART/NAME/("test-counts.npy" if part=="test" else "val-counts.npy"))[v.users]
    v.inv_ideal=1/np.cumsum(DISCOUNTS)[np.minimum(v.counts,10)-1]
    return v


def source_menu(depth,rate):
    specs=set()
    for name in ("lastfm","gowalla"):
        for seed in SEEDS:
            search=json.loads((model_dir(name,depth,seed)/f"search-{rate}.json").read_text())
            for c in search["choices"].values(): specs.add(Spec(**c["spec"]))
    for k in BY_RATE[rate]:
        for rot in (0,1): specs.add(Spec("single",k,rotate=rot))
    return sorted(specs,key=lambda s:json.dumps(s.json(),sort_keys=True))


def fit(model,rate):
    folder=model_dir(NAME,model.depth,model.seed)
    cal,sel=[view_for(model,p) for p in ("cal","select")]
    builder=Builder(model);best={};recs=[]
    def consider(family,label,obj,recipe):
        metric=sel.metrics(physical_scores(obj,sel))
        size=len(obj.block(sel.users[0],sel.ids[0]))
        row=dict(family=family,label=label,ndcg=float(metric["ndcg"].mean()),bytes=size,recipe=recipe)
        recs.append(row)
        if family not in best or row["ndcg"]>best[family]["ndcg"]:
            path=folder/f"temporal-{rate}-{family}.npz"
            obj.save(path)
            best[family]=dict(row,hash=fingerprint(obj),file=path.name)
    for spec in source_menu(model.depth,rate):
        feats=builder.features(cal,spec)
        for mode,(_,coeff) in enumerate(tune(cal,feats,spec.basis)):
            c=dict(spec=spec.json(),coeff=coeff.tolist(),grouped=mode)
            consider("pool" if spec.family=="fused" else "layer",spec.basis,from_builder(builder,spec,coeff),c)
    for teacher,u,i in factor_teachers(model,rate,cal,builder,best["layer"]["recipe"]):
        q,t,lost=compile_score(u,i)
        group="pool" if teacher=="original" else "compiled"
        # The temporal contrast uses exact physical length in each arm.
        for rot in (0,1):
            query,item=(q@ROT,t@ROT) if rot else (q,t)
            for kind in BY_RATE[rate]:
                consider(group,"score-factor-"+teacher,binary_single(query,item,kind),
                         dict(kind=kind,rotate=rot,discard=lost))
    path=FROZEN/f"temporal-L{model.depth}-s{model.seed}-{rate}.json"
    path.parent.mkdir(parents=True,exist_ok=True)
    content=json.dumps(dict(checkpoint=model.fingerprint,cal=len(cal.users),select=len(sel.users),
                                    source_specs=len(source_menu(model.depth,rate)),choices=best,
                                    all_candidates=recs),sort_keys=True,indent=1)+"\n"
    if os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1":
        if path.read_text()!=content: raise ValueError("temporal nomination mismatch")
    else: path.write_text(content)
    print("August",model.depth,model.seed,rate,{k:(v["label"],v["ndcg"]) for k,v in best.items()},flush=True)


def evaluate(model,rate):
    folder=model_dir(NAME,model.depth,model.seed)
    path=FROZEN/f"temporal-L{model.depth}-s{model.seed}-{rate}.json"
    check_frozen(path)
    record=json.loads(path.read_text())
    assert record["checkpoint"]==model.fingerprint
    v=view_for(model,"test")
    data=dict(users=v.users,positives=v.counts,covered=v.truth.sum(axis=1))
    cloud=v.metrics(-np.argsort(v.cloud,axis=1))
    for k in ("ndcg","recall"):data["cloud_"+k]=cloud[k]
    for family,c in record["choices"].items():
        obj=Portable.load(folder/c["file"])
        assert fingerprint(obj)==c["hash"] and len(obj.block(v.users[0],v.ids[0]))==c["bytes"]
        stats=v.metrics(physical_scores(obj,v))
        for k in ("ndcg","recall","hits"): data[family+"_"+k]=stats[k]
    np.savez_compressed(folder/f"september-{rate}.npz",**data)
    print("September",model.depth,model.seed,rate,len(v.users),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("fit","test"));p.add_argument("--depths",nargs="+",type=int,default=[1,3])
    p.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS))
    args=p.parse_args()
    for depth in args.depths:
        for seed in args.seeds:
            m=Backbone(NAME,depth,seed)
            for rate in (24,48): (fit if args.phase=="fit" else evaluate)(m,rate)
