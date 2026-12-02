"""Spend the second code on the first score component or on a second layer mode."""

import argparse
import json
import os

import numpy as np

from codec import KINDS, Table, byte_view
from data import CORPORA
from deployment import Portable
from extended import Contest, factor_teachers
from methods import Builder
from ranking import Backbone, ROT, View
from train import model_dir


def orthogonal_residual(left, right):
    q, other = np.split(left.astype(float),2,axis=1)
    x, y = np.split(right.astype(float),2,axis=1)
    transfer = np.linalg.lstsq(q, other, rcond=None)[0]
    residual = other - q@transfer
    return q, residual, x+y@transfer.T, y


def expected(error, cov):
    return np.einsum("ij,ij->i", error @ cov, error)


def tagged(query, first, second, detail, mask):
    if second.kind != detail.kind or not second.kind.startswith(("rb","s")):
        raise ValueError("route tag requires a nonnegative stored scale")
    data = np.where(mask[:, None], detail.rows, second.rows)
    tag = 3 if second.kind.startswith("rb") else 1
    assert not np.any(data[:,tag] & 128)
    data[:,tag] |= mask.astype(np.uint8)*128
    layout = (4, KINDS.index(first.kind), KINDS.index(second.kind), 1)
    return Portable(layout, query, np.hstack((first.rows,data)))


def shuffle_route(mask,degree):
    out = mask.copy()
    bins = np.searchsorted(np.quantile(degree,np.arange(1,10)/10),degree)
    rng = np.random.default_rng(6011)
    for group in np.unique(bins):
        idx = np.flatnonzero(bins == group)
        out[idx] = mask[rng.permutation(idx)]
    return out


def run(name,depth,seed,rates):
    model = Backbone(name,depth,seed)
    cal,select = [View(name,part,256,model.groups) for part in ("cal","select")]
    folder = model_dir(name,depth,seed)
    builder = Builder(model)
    degree = np.diff(model.fit.tocsc().indptr)
    for rate in rates:
        out = folder/f"routing-{rate}.json"
        if out.exists() and json.loads(out.read_text()).get("projection")=="direct-lstsq" and json.loads(out.read_text())["checkpoint"] == model.fingerprint:
            continue
        choices = json.loads((folder/f"search-{rate}.json").read_text())["choices"]
        contest = Contest(cal,select,folder,rate)
        kr = [("rb1","rb1"),("s1g2","s1g2")] if rate==24 else [
            ("s2g4","s2g4"),("rb2","rb2"),("s4g2","s1g2")]
        for teacher,left,right in factor_teachers(model,rate,cal,builder,choices["layer"]):
            if teacher=="original":
                continue
            q, aux_q, x, aux = orthogonal_residual(left,right)
            for rotate in (0,1):
                q1,q2,i1,i2 = [np.asarray(v @ ROT if rotate else v,dtype=np.float32) for v in (q,aux_q,x,aux)]
                qwire = byte_view(np.stack((q1,q2),axis=1),"<f2")
                c1,c2 = q1.T@q1/len(q1), q2.T@q2/len(q2)
                for k1,k2 in kr:
                    first, detail = Table.build(i1,k1), Table.build(i2,k2)
                    error0 = i1-first.vectors()
                    second = Table.build(error0,k2)
                    value_refine = expected(error0,c1) - expected(error0-second.vectors(),c1)
                    value_detail = expected(i2,c2) - expected(i2-detail.vectors(),c2)
                    candidates = []
                    for threshold in (0.0625,0.25,1.,4.):
                        mask = value_detail > threshold*value_refine
                        obj = tagged(qwire,first,second,detail,mask)
                        quality = cal.metrics(obj.score(cal)[0])["ndcg"].mean()
                        candidates.append((float(quality),threshold,mask))
                    _,threshold,mask = max(candidates,key=lambda c:c[0])
                    prefix=f"{teacher}-{k1}-{k2}-r{rotate}"
                    for tag,flags in (("route",mask),("refine",np.zeros(len(mask),bool)),
                                      ("detail",np.ones(len(mask),bool)),("shuffle",shuffle_route(mask,degree))):
                        obj=tagged(qwire,first,second,detail,flags)
                        contest.add("route-"+tag,prefix,obj,threshold=threshold,detail_fraction=float(flags.mean()),
                                    mse_gain=float(np.mean((value_detail-value_refine)*flags)))
                        if tag != "route" and contest.best["route-route"]["name"] == prefix:
                            target=folder/f"ext-{rate}-route-match-{tag}.npz"
                            temporary=target.with_suffix(".pending.npz")
                            obj.save(temporary)
                            os.replace(temporary,target)
        record=dict(checkpoint=model.fingerprint,projection="direct-lstsq",choices=contest.best,candidates=contest.rows)
        tmp=out.with_suffix(".tmp")
        tmp.write_text(json.dumps(record,indent=2)+"\n")
        os.replace(tmp,out)
        print(name,depth,seed,rate,[(k,round(v["select"],5),round(v["detail_fraction"],2))
                                    for k,v in contest.best.items()],flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset",choices=CORPORA)
    parser.add_argument("depth",type=int)
    parser.add_argument("seed",type=int)
    parser.add_argument("--rates",nargs="+",type=int,default=[24,48])
    args=parser.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates)
