"""Check the wide four-depth and subgroup bounds on the disjoint confirmation users."""

import argparse
import json

import numpy as np
from scipy import sparse

from catalog_reselect import local_view
from data import ART,FROZEN,SEEDS,check_frozen,model_dir
from deployment import Portable
from inference import EXTERNAL,bounds
from nominate import fingerprint,physical_scores
from ranking import Backbone
from records import RESULTS,csv_file


def named(k):
    return k in ("ptq-layer","ptq-parity","ptq-contrast","four","fourqat","route-route","route-detail","exposure") or k.startswith("qat-layer-")


def run(name,depth,seed):
    model=Backbone(name,depth,seed);folder=model_dir(name,depth,seed)
    with np.load(ART/name/"candidates-disjoint.npz") as z:
        view=local_view(z["users"],z["rank"],sparse.load_npz(ART/name/"test.npz"))
    ratio=np.linalg.norm(model.ud,axis=1)/np.maximum(np.linalg.norm(model.up,axis=1),1e-9)
    cut=np.quantile(ratio[np.diff(model.fit.indptr)>0],[1/3,2/3])
    for rate in (24,48):
        path=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json";check_frozen(path)
        r=json.loads(path.read_text());cache={}
        with np.load(folder/f"disjoint-{rate}.npz") as z:
            np.testing.assert_array_equal(z["users"],view.users)
            base=z["pool_ndcg"];nominated=z["layer_ndcg"]-base
        data=dict(users=view.users,nominated=nominated,degree=model.groups[view.users],
                  contrast=np.searchsorted(cut,ratio[view.users]))
        for label,rec in r["methods"].items():
            if not named(label):continue
            h=rec["hash"]
            if h not in cache:
                obj=Portable.load(folder/"packets"/(h+".npz"));assert fingerprint(obj)==h
                cache[h]=view.metrics(physical_scores(obj,view))["ndcg"]-base
            data[label]=cache[h]
        np.savez_compressed(folder/f"disjoint-menu-{rate}.npz",**data)
    print(name,depth,seed,"disjoint contender menu",flush=True)


def analyze():
    menu={"additional":{},"combined":{}}; strata={"additional":{},"combined":{}}
    for name in EXTERNAL:
        for depth in (1,3):
            for rate in (24,48):
                per=[]
                for seed in SEEDS:
                    folder=model_dir(name,depth,seed)
                    ref=json.loads((folder/f"score-test-256-{rate}.json").read_text())
                    with np.load(folder/f"disjoint-menu-{rate}.npz") as a,np.load(folder/f"score-test-256-{rate}.npz") as b:
                        assert not np.intersect1d(a["users"],b["users"]).size
                        add={k:a[k].astype(float) for k in a.files}
                        base=b[ref["roles"]["pool"]+"__ndcg"].astype(float)
                        orig={k:b[h+"__ndcg"].astype(float)-base for k,h in ref["methods"].items() if named(k)}
                        orig.update(degree=b["groups"],contrast=b["contrast_group"],nominated=b[ref["roles"]["layer"]+"__ndcg"]-base)
                    per.append((add,orig))
                keys=set.intersection(*(set(x) for x,_ in per))
                for field in ("additional","combined"):
                    for tag in sorted(k for k in keys if named(k)):
                        vectors=[x[tag] if field=="additional" else np.r_[y[tag],x[tag]] for x,y in per]
                        menu[field][name,depth,rate,tag]=np.mean(vectors,axis=0)
                    for tag in ("contrast","degree"):
                        for g in range(3):
                            infl=[]
                            for x,y in per:
                                label=x[tag] if field=="additional" else np.r_[y[tag],x[tag]]
                                val=x["nominated"] if field=="additional" else np.r_[y["nominated"],x["nominated"]]
                                mask=label==g;mu=val[mask].mean()
                                infl.append(mu+np.where(mask,(val-mu)/mask.mean(),0))
                            strata[field][name,depth,rate,tag,g]=np.mean(infl,axis=0)
    for field in menu:
        for label,values in (("menu",menu[field]),("strata",strata[field])):
            rows=[]
            for k,v in bounds(values).items():
                row=dict(dataset=k[0],depth=k[1],rate=k[2],contrast=k[3])
                if len(k)>4:row["group"]=k[4]
                rows.append(dict(row,**v))
            csv_file(RESULTS/f"{field}-{label}-replication.csv",rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("evaluate","analyze"));a=p.parse_args()
    if a.phase=="analyze":analyze()
    else:
        for name in EXTERNAL:
            for d in (1,3):
                for seed in SEEDS:run(name,d,seed)
