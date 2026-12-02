"""Transfer the frozen September scorers to 1,024 candidates and the entire fitting catalog."""

import argparse
import json

import numpy as np
from scipy import sparse
import torch

from catalog import score
from data import ART,FROZEN,SEEDS,check_frozen,model_dir
from deployment import Portable,vectors
from inference import bounds
from nominate import fingerprint,physical_scores
from ranking import Backbone,DISCOUNTS,View
from records import RESULTS,csv_file
from temporal_data import NAME


def run(device):
    folder=ART/NAME;seen=sparse.load_npz(folder/"fit.npz")+sparse.load_npz(folder/"val.npz")
    truth=sparse.load_npz(folder/"test.npz");all_counts=np.load(folder/"test-counts.npy")
    rows=[];differences={"1024":{},"catalog":{},"reachable256":{}}
    for depth in (1,3):
        for rate in (24,48):
            across={k:[] for k in differences};quality={k:[] for k in differences}
            for seed in SEEDS:
                model=Backbone(NAME,depth,seed);loc=model_dir(NAME,depth,seed)
                view=View(NAME,"test",1024,model.groups);ids=view.users;view.counts=all_counts[ids]
                view.inv_ideal=1/np.cumsum(DISCOUNTS)[np.minimum(view.counts,10)-1]
                freeze=FROZEN/f"temporal-L{depth}-s{seed}-{rate}.json";check_frozen(freeze)
                choices=json.loads(freeze.read_text())["choices"]
                scores={"1024":{},"catalog":{},"reachable256":{}}
                with np.load(loc/f"september-{rate}.npz") as z:
                    np.testing.assert_array_equal(z["users"],ids)
                    covered=z["covered"];mask=covered>0
                    ratio=np.cumsum(DISCOUNTS)[np.minimum(view.counts[mask],10)-1]/np.cumsum(DISCOUNTS)[np.minimum(covered[mask],10)-1]
                    for family in ("layer","pool"):
                        scores["reachable256"][family]=z[family+"_ndcg"][mask]*ratio
                for family in ("layer","pool"):
                    c=choices[family];obj=Portable.load(loc/c["file"]);assert fingerprint(obj)==c["hash"]
                    scores["1024"][family]=view.metrics(physical_scores(obj,view))["ndcg"]
                    q,it=vectors(obj.layout,obj.queries,obj.rows,obj.book)
                    scores["catalog"][family]=score(q,it,ids,seen,truth,device,all_counts)[0]
                for tag,vals in scores.items():
                    across[tag].append(vals["layer"]-vals["pool"]);quality[tag].append([vals["layer"].mean(),vals["pool"].mean()])
            for tag in differences:
                dif=np.mean(across[tag],axis=0);q=np.mean(quality[tag],axis=0)
                differences[tag][(NAME,depth,rate)]=dif
                rows.append(dict(analysis=tag,depth=depth,rate=rate,users=len(dif),layer_ndcg=q[0],pool_ndcg=q[1],
                                 mean_target_coverage=(float(np.mean(view.truth.sum(axis=1)/view.counts)) if tag=="1024" else
                                                       float(np.mean(truth[ids].getnnz(axis=1)/view.counts)) if tag=="catalog" else "")))
    csv_file(RESULTS/"temporal-inventory-quality.csv",rows)
    out=[]
    for tag,cells in differences.items():
        for k,d in bounds(cells).items():out.append(dict(analysis=tag,depth=k[1],rate=k[2],**d))
    csv_file(RESULTS/"temporal-inventory-paired.csv",out)
    print("September fixed-policy inventory sensitivity complete.",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    a=p.parse_args();torch.set_num_threads(2);run(a.device)
