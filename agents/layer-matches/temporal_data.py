"""A forward-time, warm-profile stress test from Retailrocket's raw view log."""

import argparse
from datetime import datetime,timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
from urllib.request import urlopen
import zipfile

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.utils.extmath import randomized_svd

from data import ART,ROOT,binary_matrix,normalized
from retrieval import top_ids


NAME="retail-time"
ARCHIVE=ROOT/"artifacts/on-device-candidate-budget/raw/retailrocket.zip"
EXPECTED="b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191"


def prepare(archive):
    folder=ART/NAME
    folder.mkdir(parents=True,exist_ok=True)
    if not archive.exists():
        archive.parent.mkdir(parents=True,exist_ok=True)
        pending=archive.with_suffix(".partial")
        url="https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/events.csv"
        with urlopen(url,timeout=90) as source,pending.open("wb") as dst:shutil.copyfileobj(source,dst)
        if sha256(pending.read_bytes()).hexdigest()!=EXPECTED:raise ValueError("Retailrocket archive hash")
        os.replace(pending,archive)
    assert sha256(archive.read_bytes()).hexdigest()==EXPECTED
    with zipfile.ZipFile(archive) as z, z.open("events.csv") as stream:
        data=pd.read_csv(stream,usecols=["timestamp","event","visitorid","itemid"],
                         dtype={"event":"category","visitorid":"int32","itemid":"int32"})
    data=data[data.event=="view"]
    cuts=[int(datetime(2015,m,1,tzinfo=timezone.utc).timestamp()*1000) for m in (8,9)]
    names=["visitorid","itemid"]
    periods=[data.loc[mask,names].drop_duplicates() for mask in (data.timestamp<cuts[0],
             (data.timestamp>=cuts[0])&(data.timestamp<cuts[1]),data.timestamp>=cuts[1])]
    core=periods[0]
    while True:
        kept=core[(core.groupby("visitorid").itemid.transform("size")>=3)&
                  (core.groupby("itemid").visitorid.transform("size")>=3)]
        if len(kept)==len(core): break
        core=kept
    users=np.sort(core.visitorid.unique()); items=np.sort(core.itemid.unique())
    shape=(len(users),len(items))
    fit=binary_matrix(np.searchsorted(users,core.visitorid),np.searchsorted(items,core.itemid),shape)
    sparse.save_npz(folder/"fit.npz",fit)
    seen=pd.MultiIndex.from_frame(periods[0])
    info={}
    for label,frame in zip(("val","test"),periods[1:]):
        known=frame[frame.visitorid.isin(users)]
        new=known[~pd.MultiIndex.from_frame(known).isin(seen)]
        available=new[new.itemid.isin(items)]
        ids=np.searchsorted(users,available.visitorid)
        mat=binary_matrix(ids,np.searchsorted(items,available.itemid),shape)
        counts=np.bincount(np.searchsorted(users,new.visitorid),minlength=len(users))
        sparse.save_npz(folder/f"{label}.npz",mat)
        np.save(folder/f"{label}-counts.npy",counts)
        info[label]=dict(period_pairs=len(frame),warm_profile_pairs=len(known),novel_warm_profile_pairs=len(new),
                         in_inventory=mat.nnz,users_with_targets=int((counts>0).sum()),
                         users_with_known_targets=int((mat.getnnz(axis=1)>0).sum()))
        seen=seen.union(pd.MultiIndex.from_frame(known),sort=False)
    # August calibration, choice and backbone stopping use disjoint users.
    # September includes every eligible warm user; all labels follow August.
    roles=np.zeros(len(users),dtype=np.int8)
    order=np.random.default_rng(18013).permutation(len(users))
    roles[order]=np.arange(len(users))%10
    np.save(folder/"roles.npy",roles)
    record=dict(dataset=NAME,shape=list(shape),fit=fit.nnz,view_events=len(data),fit_unique_pairs=len(periods[0]),
                train_end="2015-08-01T00:00:00Z",validation_end="2015-09-01T00:00:00Z",
                archive_sha256=EXPECTED,core_min=3,**info)
    (folder/"data.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record),flush=True)


def inventories(parts):
    folder=ART/NAME
    fit,val=[sparse.load_npz(folder/f"{p}.npz") for p in ("fit","val")]
    factors=folder/"cloud.npz"
    if not factors.exists():
        u,s,v=randomized_svd(normalized(fit),n_components=48,n_iter=4,random_state=1903)
        np.savez(factors,user=u*s,item=v.T)
    with np.load(factors) as z: u,i=z["user"],z["item"]
    roles=np.load(folder/"roles.npy")
    for part in parts:
        counts=np.load(folder/("test-counts.npy" if part=="test" else "val-counts.npy"))
        eligibility=(counts>0)
        if part=="cal": eligibility&=np.isin(roles,[1,2,5,6])
        if part=="select": eligibility&=np.isin(roles,[3,4,7,8,9])
        ids=np.flatnonzero(eligibility)
        np.random.default_rng(713).shuffle(ids)
        if part=="cal": ids=ids[:512]
        if part=="select": ids=ids[:1024]
        seen=fit+val if part=="test" else fit
        ranks=[]
        for start in range(0,len(ids),96):
            batch=ids[start:start+96]
            scores=u[batch]@i.T;r,c=seen[batch].nonzero();scores[r,c]=-np.inf
            ranks.append(top_ids(scores,1024))
        np.savez(folder/f"candidates-{part}.npz",users=ids.astype(np.int32),rank=np.vstack(ranks))
        print(NAME,part,len(ids),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--test-inventory",action="store_true")
    a=p.parse_args()
    if a.test_inventory:
        inventories(["test"])
    else:
        prepare(a.archive);inventories(["cal","select"])
