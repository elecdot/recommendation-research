"""Node-degree-conditioned depth mixtures that still deploy one vector per side."""

import argparse
import json
import os

import numpy as np

from codec import BY_RATE, KINDS, Table, byte_view
from data import CORPORA
from deployment import Portable
from extended import Contest
from methods import Builder
from ranking import Backbone, View, dot_at
from train import model_dir


GRID = np.array([0., -0.5, 0.5, -1., 1.], dtype=np.float32)


def run(name, depth, seed, rates):
    model = Backbone(name,depth,seed)
    folder = model_dir(name,depth,seed)
    cal,sel = [View(name,p,256,model.groups) for p in ("cal","select")]
    builder = Builder(model)
    degree = np.diff(model.fit.tocsc().indptr)
    cut = np.quantile(degree[degree>0],[1/3,2/3])
    bins = np.searchsorted(cut,degree)
    ci = bins[cal.ids]
    for rate in rates:
        out = folder/f"node-{rate}.json"
        if out.exists() and json.loads(out.read_text())["checkpoint"] == model.fingerprint:
            continue
        contest = Contest(cal,sel,folder,rate)
        for rot in (0,1):
            up,ud,ip,diff=builder.space(rot)
            for kind in BY_RATE[rate]:
                tabs, pp, dd = [], [], []
                for b in GRID:
                    tab=Table.build(ip+b*diff,kind)
                    values=tab.vectors()
                    tabs.append(tab)
                    pp.append(dot_at(up[cal.users],values,cal.ids))
                    dd.append(dot_at(ud[cal.users],values,cal.ids))
                def score(ai,bi):
                    p=np.choose(bi[ci],pp)
                    d=np.choose(bi[ci],dd)
                    return p+GRID[ai[cal.groups],None]*d
                ai,bi=np.zeros(3,dtype=int),np.zeros(3,dtype=int)
                for _ in range(2):
                    for axis,idx in enumerate((bi,ai)):
                        for g in range(3):
                            tests=[]
                            for j in range(len(GRID)):
                                idx[g]=j
                                tests.append(cal.metrics(score(ai,bi))["ndcg"].mean())
                            idx[g]=int(np.argmax(tests))
                q=up+GRID[ai[model.groups],None]*ud
                rows=tabs[0].rows.copy()
                for g,j in enumerate(bi):
                    rows[bins==g]=tabs[j].rows[bins==g]
                obj=Portable((0,KINDS.index(kind),255,1),byte_view(q,"<f4"),rows)
                contest.add("nodepool",f"{kind}-r{rot}",obj,a=GRID[ai].tolist(),b=GRID[bi].tolist())
        tmp=out.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(checkpoint=model.fingerprint,choices=contest.best,candidates=contest.rows),indent=2)+"\n")
        os.replace(tmp,out)
        print(name,depth,seed,rate,"nodepool",contest.best["nodepool"],flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--rates",nargs="+",type=int,default=[24,48])
    args=parser.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates)
