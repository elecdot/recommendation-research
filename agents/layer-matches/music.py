"""Independent music-release challenge to the one-hop, 48-byte LastFM observation."""

import argparse
import json
import os

import numpy as np
import torch

import compact_profile
import exposure
import extended
import hard_items
import nodepool
import postcompile
import qat
import refine
import retrieval
import routing
import tagpool
from confirm import confirm
from data import ART,FROZEN,SEEDS,model_dir
from inference import bounds
from nominate import nominate
from ranking import Backbone
from records import RESULTS,csv_file
from search import nomination
from train import train


NAME="lastfm360";RATE=48;DEPTH=1


def phase(cmd,seed,device):
    if cmd=="train":
        train(NAME,DEPTH,seed,device,7000,64);return
    if cmd=="develop":
        nomination(Backbone(NAME,DEPTH,seed),RATE)
        for stage in (extended.run,nodepool.run,routing.run,tagpool.run):
            stage(NAME,DEPTH,seed,[RATE])
        exposure.run(NAME,DEPTH,seed,[RATE],"select")
    elif cmd=="adapt":
        qat.run(NAME,DEPTH,seed,device,[RATE],("bpr","distill","hard","hard-standard"))
        refine.run(NAME,DEPTH,seed,device,[RATE])
    elif cmd=="freeze":
        postcompile.run(NAME,DEPTH,seed,[RATE])
        nominate(NAME,DEPTH,seed,RATE,verify=os.environ.get("LAYER_MATCHES_VERIFY_FREEZE")=="1")
        compact_profile.run(NAME,DEPTH,seed,RATE,"fit")
    elif cmd=="test":
        confirm(NAME,DEPTH,seed,RATE,"test",256)
        compact_profile.run(NAME,DEPTH,seed,RATE,"test")


def analyze():
    per=[];paired={};seeds=[]
    for seed in SEEDS:
        folder=model_dir(NAME,DEPTH,seed)
        proof=json.loads((folder/f"score-test-256-{RATE}.json").read_text())
        with np.load(folder/f"score-test-256-{RATE}.npz") as z,np.load(folder/f"profile-{RATE}.npz") as small:
            r={k:z[h+"__ndcg"].astype(float) for k,h in proof["roles"].items()}
            r["cloud"]=z["cloud__ndcg"];r["float"]=z["float__ndcg"]
            r["small-layer"]=small["layer_ndcg"];r["small-pool"]=small["pool_ndcg"]
            seeds.append(r)
            per.append(dict(dataset=NAME,seed=seed,users=len(z["users"]),coverage=np.mean(z["covered"]/z["positives"]),
                            **{k:a.mean() for k,a in r.items()}))
    for label,a,b in (("main","layer","pool"),("strict-single","layer","one"),("small-profile","small-layer","small-pool")):
        paired[NAME,label]=np.mean([s[a]-s[b] for s in seeds],axis=0)
    csv_file(RESULTS/"music-transfer.csv",per)
    csv_file(RESULTS/"music-transfer-paired.csv",[dict(dataset=k[0],contrast=k[1],**v) for k,v in bounds(paired).items()])
    (RESULTS/"music-data.json").write_bytes((ART/NAME/"data.json").read_bytes())
    rows=[]
    for seed in SEEDS:
        meta=json.loads((model_dir(NAME,DEPTH,seed)/"train.json").read_text())
        sel=json.loads((FROZEN/f"{NAME}-L1-s{seed}-48.json").read_text())
        rows.append(dict(seed=seed,stopping_checkpoint=meta["best_step"],weight_hash=meta["base_hash"],
                         pool=sel["primary"]["pool"],layer=sel["primary"]["layer"]))
    csv_file(RESULTS/"music-choices.csv",rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=("inventories","test-inventory","train","hard","develop","adapt","freeze","test","analyze"))
    p.add_argument("--device",choices=("cuda","cpu"),default="cuda");p.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS))
    a=p.parse_args();torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False
    if a.phase=="inventories":retrieval.prepare(NAME,["cal","select"])
    elif a.phase=="test-inventory":retrieval.prepare(NAME,["test"])
    elif a.phase=="hard":hard_items.prepare(NAME,a.device)
    elif a.phase=="analyze":analyze()
    else:
        for seed in a.seeds:phase(a.phase,seed,a.device)
