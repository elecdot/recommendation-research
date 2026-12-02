"""Mine negative-sampling inventories from fitting edges and the common cloud retriever."""

import argparse
import os

import numpy as np
from scipy import sparse
import torch

from data import ART, CORPORA


def prepare(dataset, device):
    folder=ART/dataset
    out=folder/"train-hard.npy"
    if out.exists() and (folder/"train-pool.npy").exists():
        return
    with np.load(folder/"cloud.npz") as cloud:
        u,i=[torch.as_tensor(cloud[k],device=device) for k in ("user","item")]
    fit=sparse.load_npz(folder/"fit.npz")
    result=np.empty((len(u),256),dtype=np.int32)
    pool=np.empty_like(result)
    with torch.no_grad():
        for start in range(0,len(u),192):
            scores=u[start:start+192]@i.T
            rr,cc=fit[start:start+192].nonzero()
            scores[rr,cc]=-torch.inf
            # Ignore the very top 16 potential false negatives.
            ranked=scores.topk(272,dim=1).indices.cpu().numpy()
            result[start:start+192]=ranked[:,16:]
            pool[start:start+192]=ranked[:,:256]
    tmp=out.with_suffix(".pending.npy")
    np.save(tmp,result)
    os.replace(tmp,out)
    tmp=folder/"train-pool.pending.npy"
    np.save(tmp,pool)
    os.replace(tmp,folder/"train-pool.npy")
    print(dataset,result.shape,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets",nargs="+",choices=CORPORA)
    parser.add_argument("--device",choices=("cuda","cpu"),default="cuda")
    args=parser.parse_args()
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32=False
    for name in args.datasets:
        prepare(name,args.device)
