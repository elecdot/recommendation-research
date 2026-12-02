"""Hold users, inventory and rankings fixed while exchanging the two target sets."""

import json

import numpy as np
from scipy import sparse

from cloud_fusion import fusion,inverse_rank
from data import ART,FROZEN,SEEDS,check_frozen,labels_at,model_dir
from deployment import Portable
from inference import EXTERNAL,bounds
from nominate import fingerprint,physical_scores
from ranking import DISCOUNTS,View
from records import RESULTS,csv_file
from retrieval import top_ids


def main():
    rows=[];effects={}
    for name in EXTERNAL:
        folder=ART/name
        fit,val,test=[sparse.load_npz(folder/f"{part}.npz") for part in ("fit","val","test")]
        with np.load(folder/"cloud-order-users.npz") as fresh:users=fresh["users"]
        users=users[(val[users].getnnz(axis=1)>0)&(test[users].getnnz(axis=1)>0)]
        with np.load(folder/"cloud.npz") as factors:u,i=factors["user"],factors["item"]
        rank=[]
        for start in range(0,len(users),96):
            batch=users[start:start+96]
            scores=u[batch]@i.T;r,c=fit[batch].nonzero();scores[r,c]=-np.inf
            rank.append(top_ids(scores,256))
        cloud=np.vstack(rank);view=object.__new__(View);view.users=users;view.ids=np.sort(cloud,axis=1)
        crank=np.argsort(cloud,axis=1)+1
        def per_positive(scores,truth):
            order=np.argsort(-scores,axis=1,kind="stable")[:,:10]
            ids=np.take_along_axis(view.ids,order,axis=1)
            return (labels_at(truth,users,ids)@DISCOUNTS)/truth[users].getnnz(axis=1)
        cloud_values=[per_positive(-crank,t) for t in (val,test)]
        for depth in (1,3):
            for rate in (24,48):
                gains=[[],[]];raw=[[],[]]
                for seed in SEEDS:
                    path=FROZEN/f"cloud-{name}-L{depth}-s{seed}-{rate}.json";check_frozen(path)
                    rec=json.loads(path.read_text());c=rec["methods"][rec["choices"]["pool"]]
                    obj=Portable.load(model_dir(name,depth,seed)/"packets"/(c["hash"]+".npz"))
                    assert fingerprint(obj)==c["hash"]
                    score=physical_scores(obj,view);combined=fusion(crank,inverse_rank(score),c["rule"])
                    for j,t in enumerate((val,test)):
                        gains[j].append(per_positive(combined,t)-cloud_values[j])
                        raw[j].append(per_positive(score,t)-cloud_values[j])
                v,t=[np.mean(z,axis=0) for z in gains]
                effects[name,depth,rate]=t-v
                rows.append(dict(dataset=name,depth=depth,rate=rate,users=len(users),validation_cloud=cloud_values[0].mean(),
                                 test_cloud=cloud_values[1].mean(),validation_blend_increment=v.mean(),test_blend_increment=t.mean(),
                                 validation_raw_increment=np.mean(raw[0]),test_raw_increment=np.mean(raw[1])))
    csv_file(RESULTS/"target-shift.csv",rows)
    csv_file(RESULTS/"target-shift-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],**v) for k,v in bounds(effects).items()])


if __name__=="__main__":main()
