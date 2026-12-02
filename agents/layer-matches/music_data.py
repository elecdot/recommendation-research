"""Prepare a separately released music graph to probe the small LastFM estimate."""

import argparse
import json
import os
from pathlib import Path
from urllib.request import urlopen
import shutil

import h5py
import numpy as np
from scipy import sparse

from data import ART
from hashlib import file_digest


NAME="lastfm360"
SHA="bc736cc9e1c5d78db5593358c1e329e7184e46a92a1d398122863815648e64cf"


def prepare(path):
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        temporary=path.with_suffix(".partial")
        url="https://github.com/benfred/recommender_data/releases/download/v1.0/lastfm_360k.hdf5"
        with urlopen(url,timeout=90) as src,temporary.open("wb") as out:shutil.copyfileobj(src,out)
        with temporary.open("rb") as f:assert file_digest(f,"sha256").hexdigest()==SHA
        os.replace(temporary,path)
    with path.open("rb") as f:assert file_digest(f,"sha256").hexdigest()==SHA
    with h5py.File(path) as f:
        group=f["artist_user_plays"]
        shape=(len(f["artist"]),len(f["user"]))
        matrix=sparse.csr_matrix((group["data"][:],group["indices"][:],group["indptr"][:]),shape=shape)
    matrix.eliminate_zeros()
    assert matrix.nnz==17535605 and np.all(matrix.data>0)
    rows=matrix.T.tocsr()
    eligible=np.flatnonzero(np.diff(rows.indptr)>=20)
    rng=np.random.default_rng(20261203)
    sampled=np.sort(rng.choice(eligible,24000,replace=False))
    obs=rows[sampled].tocsr();obs.sort_indices()
    obs.data[:]=1
    split=np.zeros(obs.nnz,dtype=np.int8)
    rng=np.random.default_rng(61143)
    for a,b in zip(obs.indptr[:-1],obs.indptr[1:]):
        perm=rng.permutation(b-a);n=max(1,round((b-a)*0.15))
        split[a+perm[:n]]=1;split[a+perm[n:2*n]]=2
    u,i=obs.nonzero()
    graphs=[sparse.csr_matrix((np.ones(np.sum(split==k),np.float32),(u[split==k],i[split==k])),shape=obs.shape)
            for k in range(3)]
    keep=np.flatnonzero(graphs[0].getnnz(axis=0)>=5)
    warm=graphs[0][:,keep].getnnz(axis=1)>0
    folder=ART/NAME;folder.mkdir(parents=True,exist_ok=True)
    record=dict(dataset=NAME,source_sha256=SHA,positive_pairs=matrix.nnz,original_artist_user_shape=list(shape),
                sampled_users=24000,eligible_users=len(eligible),retained_users=int(warm.sum()),known_artists=len(keep),
                sampling_seed=20261203,split_seed=61143,fit_artist_min=5)
    for name,g in zip(("fit","val","test"),graphs):
        table=g[warm][:,keep].tocsr()
        sparse.save_npz(folder/f"{name}.npz",table)
        counts=g[warm].getnnz(axis=1)
        if name!="fit":np.save(folder/f"{name}-counts.npy",counts)
        record[name]=dict(known_pairs=table.nnz,all_pairs=int(counts.sum()))
    roles=np.empty(warm.sum(),dtype=np.int8)
    identities=np.random.default_rng(18013).permutation(len(roles))
    roles[identities]=np.arange(len(roles))%10
    np.save(folder/"roles.npy",roles)
    np.savez(folder/"mapping.npz",sampled_user_rows=sampled[warm],artist_rows=keep)
    (folder/"data.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=ART/"music-source/lastfm_360k.hdf5")
    prepare(p.parse_args().source)
