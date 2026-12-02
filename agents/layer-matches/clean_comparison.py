"""Measure a separate source export's complete LastFM outcome against this run."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from data import ART,FROZEN,ROOT
from records import RESULTS


def digest(p):
    with p.open("rb") as f:return file_digest(f,"sha256").hexdigest()


def run(root):
    ref=ART/"lastfm";clean=root/"objects"/"lastfm";name="L1-d64-s2020"
    files={s:digest(ref/s)==digest(clean/s) for s in ("data.json","fit.npz","val.npz","test.npz","roles.npy",
                                                        "candidates-cal.npz","candidates-select.npz","candidates-test.npz")}
    a,b=[json.loads((p/name/"train.json").read_text()) for p in (ref,clean)]
    x,y=[np.load(p/name/"base.npy") for p in (ref,clean)]
    evidence=dict(files_identical=files,original_hash=a["base_hash"],refit_hash=b["base_hash"],
                  original_best_step=a["best_step"],refit_best_step=b["best_step"],
                  max_weight_difference=float(abs(x-y).max()),relative_weight_discrepancy=float(np.linalg.norm(x-y)/np.linalg.norm(x)),
                  maximum_stopping_ndcg_change=max(abs(v[1]-w[1]) for v,w in zip(a["history"],b["history"])),
                  original_trace_length=len(a["history"]),repeat_trace_length=len(b["history"]))
    outcomes=[]
    for rate in (24,48):
        f=f"lastfm-L1-s2020-{rate}.json"
        old,new=[json.loads(p.read_text()) for p in (FROZEN/f,root/"frozen"/f)]
        oldp,newp=[json.loads((p/name/f"score-test-256-{rate}.json").read_text()) for p in (ref,clean)]
        with np.load(ref/name/f"score-test-256-{rate}.npz") as left,np.load(clean/name/f"score-test-256-{rate}.npz") as right:
            np.testing.assert_array_equal(left["users"],right["users"])
            row=dict(rate=rate,users=len(left["users"]))
            effects=[]
            for role in ("pool","layer","one"):
                xo,yo=oldp["roles"][role],newp["roles"][role]
                x,y=left[xo+"__ndcg"],right[yo+"__ndcg"]
                row[role]=dict(original_method=old["primary"][role],refit_method=new["primary"][role],
                               original_mean=float(x.astype(float).mean()),refit_mean=float(y.astype(float).mean()),
                               exact_top10_fraction=float(np.all(left[xo+"__top"]==right[yo+"__top"],axis=1).mean()),
                               identical_payload_model=xo==yo)
            row["original_layer_minus_pool"]=row["layer"]["original_mean"]-row["pool"]["original_mean"]
            row["repeat_layer_minus_pool"]=row["layer"]["refit_mean"]-row["pool"]["refit_mean"]
            outcomes.append(row)
    evidence["outcomes"]=outcomes
    evidence["source_export"]=root.name.removeprefix("independent-")
    (RESULTS/"independent-refit.json").write_text(json.dumps(evidence,indent=2)+"\n")
    print(json.dumps(evidence,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT/"artifacts/layer-matches/independent-993873d")
    run(p.parse_args().root)
