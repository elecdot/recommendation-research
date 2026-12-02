"""Check whether an improving adaptation at its update ceiling changes the decision."""

import argparse
import json
import os

import torch

from data import CORPORA,SEEDS
from qat import fit_one
from ranking import Backbone,View
from train import model_dir


def run(name,depth,seed,device,rates=(24,48)):
    model=Backbone(name,depth,seed); folder=model_dir(name,depth,seed)
    cal,sel=[View(name,p,256,model.groups) for p in ("cal","select")]
    for rate in rates:
        result={}
        for family in ("layer","fused"):
            fits=[json.loads((folder/f"qat-{rate}-{family}-{mode}.json").read_text())
                  for mode in ("bpr","distill","hard","hard-standard")]
            best=max(fits,key=lambda x:x["select"])
            gain=best["history"][-1][1]-best["history"][-2][1]
            result[family]=dict(mode=best["mode"],last_cal_gain=gain,extended=False)
            if best["best_step"]==600 and gain>0:
                mode="long-"+best["mode"]
                start=dict(spec=best["spec"],coeff=best["coeff"],base=best["base"],source_signature=best["signature"])
                fit_one(model,rate,family,mode,start,device,cal,sel,restart=best["base"])
                result[family].update(extended=True,record=f"qat-{rate}-{family}-{mode}.json")
        out=folder/f"refinement-{rate}.json";tmp=out.with_suffix(".tmp")
        tmp.write_text(json.dumps(result,indent=2)+"\n");os.replace(tmp,out)
        print(name,depth,seed,rate,"extended",[(k,v["extended"]) for k,v in result.items()],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("datasets",nargs="+",choices=CORPORA);p.add_argument("--depths",nargs="+",type=int,default=[1,3])
    p.add_argument("--seeds",nargs="+",type=int,default=list(SEEDS));p.add_argument("--device",choices=("cuda","cpu"),default="cuda")
    p.add_argument("--ready",action="store_true")
    args=p.parse_args()
    torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False
    for depth in args.depths:
        for seed in args.seeds:
            for name in args.datasets:
                folder=model_dir(name,depth,seed)
                if args.ready and not all((folder/f"qat-{r}-{f}-{m}.json").exists() for r in (24,48)
                                          for f in ("layer","fused") for m in ("bpr","distill","hard","hard-standard")): continue
                run(name,depth,seed,args.device)
