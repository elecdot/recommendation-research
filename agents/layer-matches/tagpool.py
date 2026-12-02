"""Give a pooled item source the same free per-item coding tag as the layer router."""

import argparse
import json
import os

import numpy as np

from codec import Table,byte_view
from data import CORPORA
from extended import Contest
from ranking import Backbone,ROT,View
from routing import expected,tagged
from train import model_dir


def run(name,depth,seed,rates):
    model=Backbone(name,depth,seed)
    folder=model_dir(name,depth,seed)
    cal,select=[View(name,p,256,model.groups) for p in ("cal","select")]
    deg=np.diff(model.fit.tocsc().indptr)
    group=np.searchsorted(np.quantile(deg[deg>0],[1/3,2/3]),deg)
    for rate in rates:
        out=folder/f"tagpool-{rate}.json"
        if out.exists(): continue
        node=json.loads((folder/f"node-{rate}.json").read_text())["choices"]["nodepool"]
        contest=Contest(cal,select,folder,rate)
        choices=[("original",[0]*3,[0]*3),("node",node["a"],node["b"])]
        for label,a,b in choices:
            query=model.up+np.asarray(a,dtype=np.float32)[model.groups,None]*model.ud
            item=model.ip+np.asarray(b,dtype=np.float32)[group,None]*model.idiff
            for orientation in (0,1):
                q,x=(query@ROT,item@ROT) if orientation else (query,item)
                qh=q@ROT
                qw=byte_view(np.stack((q,qh),axis=1),"<f2")
                cov=q.T@q/len(q)
                kinds=[("rb1","rb1"),("s1g2","s1g2")] if rate==24 else [
                    ("rb2","rb2"),("s2g4","s2g4"),("s4g2","s1g2")]
                for k1,k2 in kinds:
                    first=Table.build(x,k1)
                    error=x-first.vectors()
                    direct=Table.build(error,k2)
                    rotated=Table.build(error@ROT,k2)
                    e0=expected(error-direct.vectors(),cov)
                    e1=expected(error-rotated.vectors()@ROT.T,cov)
                    mask=e1<e0
                    contest.add("tagpool",f"{label}-{k1}-{k2}-r{orientation}",
                                tagged(qw,first,direct,rotated,mask),rotated_fraction=float(mask.mean()))
        tmp=out.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(checkpoint=model.fingerprint,choices=contest.best,candidates=contest.rows),indent=2)+"\n")
        os.replace(tmp,out)
        print(name,depth,seed,rate,"tagpool",contest.best["tagpool"]["select"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",choices=CORPORA);p.add_argument("depth",type=int);p.add_argument("seed",type=int)
    p.add_argument("--rates",nargs="+",type=int,default=[24,48])
    args=p.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates)
