"""Paired scale and precision interventions on an otherwise fixed cutoff."""

import argparse
import json

import numpy as np

from codec import Table
from data import CORPORA
from ranking import Backbone, View, dot_at
from train import model_dir


BETAS = (0., 0.0625, 0.125, 0.25, 0.5, 1., 2., 4.)


def fields(model, view, rate):
    kind = "rb1" if rate == 24 else "rb2"
    users = [model.up[view.users] + model.ud[view.users], model.up[view.users] - model.ud[view.users]]
    items = [model.ip + model.idiff, model.ip - model.idiff]
    uq = [Table.build(x,kind).vectors() for x in users]
    iq = [Table.build(x,kind).vectors() for x in items]
    result = {}
    for key, u, i in (("ff",users,items),("qq",uq,iq),("fq",users,iq),("qf",uq,items)):
        result["base-"+key] = dot_at(u[0],i[0],view.ids) + dot_at(u[1],i[1],view.ids)
        result["history-"+key] = dot_at(u[1],i[0],view.ids)
        result["listener-"+key] = dot_at(u[0],i[1],view.ids)
    return result


def near_boundary(ref, term, approximate):
    order = np.argsort(-ref, axis=1, kind="stable")
    upper, lower = order[:, 5:10], order[:, 10:15]
    fp = np.take_along_axis(term,upper,axis=1)[:,:,None] - np.take_along_axis(term,lower,axis=1)[:,None,:]
    alt = np.take_along_axis(approximate,upper,axis=1)[:,:,None] - np.take_along_axis(approximate,lower,axis=1)[:,None,:]
    return dict(pair_flips=int((fp*alt<0).sum()), pair_ties=int(((fp!=0)&(alt==0)).sum()),
                comparable_pairs=int((fp!=0).sum()))


def run(name,depth,seed,part):
    model = Backbone(name,depth,seed)
    folder = model_dir(name,depth,seed)
    cal = View(name,"cal",256,model.groups)
    view = View(name,part,256,model.groups)
    if part == "test":
        for field in ("users","cloud","ids","truth","counts","inv_ideal","groups"):
            setattr(view, field, getattr(view,field)[:4096])
    records = []
    users = {"users":view.users}
    for rate in (24,48):
        f, g = fields(model,cal,rate), fields(model,view,rate)
        reference = g["base-ff"] + g["history-ff"] + g["listener-ff"]
        for base, cross in (("ff","ff"),("ff","qq"),("qq","qq"),("qq","fq"),
                            ("qq","qf"),("qq","ff"),("fq","fq")):
            baseline = view.metrics(g["base-"+base])
            for term in ("history","listener"):
                c = f[term+"-"+cross]
                options = [cal.metrics(f["base-"+base]+b*c)["ndcg"].mean() for b in BETAS]
                beta = BETAS[int(np.argmax(options))]
                t = g[term+"-"+cross]
                pairs = near_boundary(reference,g[term+"-ff"],t)
                for mode, weight in (("unit",1.),("cal",beta)):
                    values = view.metrics(g["base-"+base]+weight*t)
                    # IDs can repeat between users. Compare membership within each user's top ten.
                    btop, atop = baseline["top"], values["top"]
                    changed_in = ~np.any(atop[:,:,None] == btop[:,None,:], axis=2)
                    changed_out = ~np.any(btop[:,:,None] == atop[:,None,:], axis=2)
                    cols_a = np.argsort(-(g["base-"+base]+weight*t),axis=1,kind="stable")[:,:10]
                    cols_b = np.argsort(-g["base-"+base],axis=1,kind="stable")[:,:10]
                    gained = (changed_in * np.take_along_axis(view.truth,cols_a,axis=1)).sum()
                    lost = (changed_out * np.take_along_axis(view.truth,cols_b,axis=1)).sum()
                    delta = values["ndcg"] - baseline["ndcg"]
                    key = f"{rate}-{base}-{cross}-{term}-{mode}"
                    users[key] = delta.astype(np.float32)
                    records.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,base=base,
                                        cross=cross,term=term,mode=mode,beta=weight,delta=float(delta.mean()),
                                        base_ndcg=float(baseline["ndcg"].mean()),ndcg=float(values["ndcg"].mean()),
                                        gained=int(gained),lost=int(lost),users=len(view.users),**pairs))
    (folder/f"mechanism-{part}.json").write_text(json.dumps(records,indent=2)+"\n")
    np.savez_compressed(folder/f"mechanism-{part}.npz", **users)
    print(name,depth,seed,part,"precision contrasts",len(records),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--part",choices=("select","test"),default="select")
    args = parser.parse_args()
    run(args.dataset,args.depth,args.seed,args.part)
