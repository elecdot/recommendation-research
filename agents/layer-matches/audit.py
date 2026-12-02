"""Check raw split boundaries, cloud retrieval, shipped ranks, and paired estimates."""

import csv
from hashlib import sha256
import json

import numpy as np
from scipy import sparse

from data import ART,CORPORA,FROZEN,SEEDS,model_dir
from deployment import Portable,score_block
from nominate import digest,fingerprint
from records import RESULTS
from retrieval import top_ids


def main():
    tick=0;blocks=0;rankings=0;hashes=set();data={}
    check_effect={}
    for name in CORPORA:
        directory=ART/name
        fit,val,truth=[sparse.load_npz(directory/f"{s}.npz") for s in ("fit","val","test")]
        assert not fit.multiply(val).nnz and not fit.multiply(truth).nnz and not val.multiply(truth).nnz
        seen=fit+val
        with np.load(directory/"candidates-test.npz") as z: users=z["users"];inventory=z["rank"]
        with np.load(directory/"candidates-select.npz") as z: nomination=set(z["users"])
        with np.load(directory/"candidates-cal.npz") as z: calibration=set(z["users"])
        assert nomination.isdisjoint(users) and calibration.isdisjoint(users) and nomination.isdisjoint(calibration)
        indices=np.linspace(0,len(users)-1,min(len(users),31),dtype=int)
        with np.load(directory/"cloud.npz") as z:
            values=z["user"][users[indices]]@z["item"].T
        r,c=seen[users[indices]].nonzero();values[r,c]=-np.inf
        # Re-evaluation can round close non-tied float32 scores differently
        # across BLAS batch sizes. Check the full selected set and order tolerance.
        actual=top_ids(values,1024)
        observed=np.take_along_axis(values,inventory[indices],axis=1)
        optimal=np.take_along_axis(values,actual,axis=1)
        np.testing.assert_allclose(observed,optimal,rtol=5e-5,atol=2e-7)
        assert np.all(np.isfinite(observed)) and np.all(np.diff(np.sort(inventory[indices],axis=1),axis=1)>0)
        data[name]=dict(confirmation_users=len(users),tested_cloud_rows=len(indices),
                        fit=fit.nnz,val=val.nnz,test=truth.nnz)
        for depth in (1,3):
            for rate in (24,48):
                effect=[]
                for seed in SEEDS:
                    folder=model_dir(name,depth,seed)
                    src=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
                    m=json.loads(src.read_text())
                    proof=json.loads((folder/f"score-test-256-{rate}.json").read_text())
                    assert proof["manifest"]==digest(src)
                    result=folder/f"score-test-256-{rate}.npz"
                    assert proof["outputs_sha256"]==digest(result)
                    with np.load(result) as z:
                        np.testing.assert_array_equal(z["users"],users)
                        effect.append(z[proof["roles"]["layer"]+"__ndcg"].astype(float)
                                      -z[proof["roles"]["pool"]+"__ndcg"])
                        for role in ("pool","layer","one"):
                            h=proof["roles"][role]
                            if (name,depth,seed,rate,h) in hashes: continue
                            hashes.add((name,depth,seed,rate,h))
                            obj=Portable.load(folder/"packets"/(h+".npz"));assert fingerprint(obj)==h
                            price=16+256+256*(4+rate)
                            assert m["methods"][m["primary"][role]]["bytes"]==price
                            for j in indices[::3]:
                                uid=users[j];candidate=np.sort(inventory[j,:256])
                                payload=obj.block(uid,candidate);ids,s=score_block(payload)
                                top=ids[np.lexsort((ids,-s))[:10]]
                                np.testing.assert_array_equal(top,z[h+"__top"][j])
                                assert len(payload)==price
                                target=set(truth.indices[truth.indptr[uid]:truth.indptr[uid+1]].tolist())
                                dcg=sum(1/np.log2(k+2) for k,v in enumerate(top) if v in target)
                                idcg=sum(1/np.log2(k+2) for k in range(min(10,len(target))))
                                assert abs(dcg/idcg-float(z[h+"__ndcg"][j]))<5e-8
                                rankings+=1
                    blocks+=sum(o["hashed_blocks"] for o in proof["payloads"].values())
                    tick+=1
                check_effect[(name,depth,rate)]=float(np.mean(effect))
    differences=[]
    for domain in ("external","development"):
        with (RESULTS/f"{domain}-256-paired.csv").open() as f:
            for r in csv.DictReader(f):
                differences.append(abs(float(r["delta"])-check_effect[r["dataset"],int(r["depth"]),int(r["rate"])]))
    assert max(differences)<1e-12
    files=sorted(FROZEN.glob("*.json"));h=sha256()
    for path in files:h.update(path.name.encode());h.update(path.read_bytes())
    info=dict(data=data,main_nomination_cells=tick,primary_length_bytes=[7440,13584],
              independently_reranked_blocks=rankings,score_file_block_hashes_counted=blocks,
              max_primary_mean_error=max(differences),freeze_files=len(files),combined_freeze_sha256=h.hexdigest())
    (RESULTS/"audit.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info),flush=True)


if __name__=="__main__": main()
