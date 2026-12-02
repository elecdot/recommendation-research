"""Isolate the opening checkpoint, user cohort, inventory and cross-term precision."""

from hashlib import sha256
import importlib.util
import shutil
import subprocess

import numpy as np
from sklearn.utils.extmath import randomized_svd

from data import ART,ROOT
from ranking import DISCOUNTS
from records import RESULTS,csv_file
from retrieval import top_ids


def main():
    probe=ROOT/"experiments/layer-matches/lastfm_probe.py"
    spec=importlib.util.spec_from_file_location("opening_probe",probe)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    archive=ROOT/"artifacts/layer-matches"
    wanted="103ff2ad304fa612669ba84680fb6859dc2393914d200ab3dfaa751becd9375a"
    def checkpoints():
        return [p for p in archive.glob("lastfm.*/code/checkpoints/lgn-lastfm-1-64.pth.tar")
                if sha256(p.read_bytes()).hexdigest()==wanted]
    checkpoint=ART/"opening-reference.pth"
    if not checkpoint.is_file():
        candidates=checkpoints()
        if not candidates:
            subprocess.run(["bash",str(probe.with_name("run_lastfm.sh"))],cwd=ROOT,check=True)
            candidates=checkpoints()
        if not candidates:raise ValueError("the opening checkpoint differs from the reference SHA-256")
        ART.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(candidates[0],checkpoint)
    assert sha256(checkpoint.read_bytes()).hexdigest()==wanted
    weight=module.torch.load(checkpoint,map_location="cpu",weights_only=True)
    u0,i0=[weight[k].numpy().astype(float) for k in ("embedding_user.weight","embedding_item.weight")]
    data=module.UPSTREAM/"data/lastfm"
    fit,test=[module.interactions(data/n,(len(u0),len(i0))) for n in ("data1.txt","test1.txt")]
    du=np.asarray(fit.sum(axis=1)).ravel().clip(1);di=np.asarray(fit.sum(axis=0)).ravel().clip(1)
    norm=fit.multiply(du[:,None]**-0.5).multiply(di**-0.5).tocsr()
    u1,i1=norm@i0,norm.T@u0
    uq0,uq1,iq0,iq1=[module.encode(v) for v in (u0,u1,i0,i1)]
    uf0,uf1,if0,if1=[module.decode(x) for x in (uq0,uq1,iq0,iq1)]
    us,s,it=randomized_svd(norm,n_components=48,n_iter=4,random_state=1903)
    rows=[]
    settings=(("float","float"),("binary","binary"),("binary","float-user"),("binary","float-item"),
              ("binary","float-both"),("float-user","float-user"))
    records={}
    for cohort in ("calibration","opening","other-users"):
        uid=np.flatnonzero(test.getnnz(axis=1))
        if cohort=="other-users":
            uid=uid[uid%5>=2]
        else:
            uid=uid[uid%5==(1 if cohort=="calibration" else 0)]
        seen=fit[uid].toarray()>0
        target=test[uid].toarray()>0
        target_count=target.sum(axis=1)
        ideal=np.cumsum(DISCOUNTS)[target_count.clip(1,10)-1]
        cloud=(us[uid]*s)@it;cloud[seen]=-np.inf
        lists={"catalog":None,"cloud256":np.sort(top_ids(cloud,256),axis=1)}
        dff=u0[uid]@i0.T+u1[uid]@i1.T
        dqq=module.binary_dot((uq0[0][uid],uq0[1][uid]),iq0)+module.binary_dot((uq1[0][uid],uq1[1][uid]),iq1)
        dfq=u0[uid]@if0.T+u1[uid]@if1.T
        terms={"float":u1[uid]@i0.T,"binary":module.binary_dot((uq1[0][uid],uq1[1][uid]),iq0),
               "float-user":u1[uid]@if0.T,"float-item":uf1[uid]@i0.T}
        terms["float-both"]=terms["float"]
        for inv,ids in lists.items():
            for base,added in settings:
                d={"float":dff,"binary":dqq,"float-user":dfq}[base]
                h=terms[added]
                if ids is not None:
                    b=np.take_along_axis(d,ids,axis=1);t=np.take_along_axis(h,ids,axis=1)
                    truth=np.take_along_axis(target,ids,axis=1)
                else:
                    b=np.where(seen,-np.inf,d);t=h;truth=target
                def metric(beta):
                    top=top_ids(b+beta*t,10)
                    hits=np.take_along_axis(truth,top,axis=1)
                    return int(hits.sum()),float(np.mean((hits@DISCOUNTS)/ideal))
                key=(inv,base,added)
                if cohort=="calibration":
                    grid=(0,0.0625,0.125,0.25,0.5,1,2,4)
                    records[key]=max(grid,key=lambda x:metric(x)[1])
                else:
                    h0,n0=metric(0)
                    for rule,beta in (("unit",1),("calibrated",records[key])):
                        nh,nd=metric(beta)
                        rows.append(dict(cohort=cohort,users=len(uid),inventory=inv,base=base,cross=added,
                                         rule=rule,beta=beta,base_hits=h0,hits=nh,delta_hits=nh-h0,
                                         base_ndcg=n0,ndcg=nd,delta_ndcg=nd-n0))
    assert any(r["cohort"]=="opening" and r["inventory"]=="catalog" and r["rule"]=="unit" and
               r["base"]=="float" and r["hits"]==262 for r in rows)
    assert any(r["cohort"]=="opening" and r["inventory"]=="catalog" and r["rule"]=="unit" and
               r["cross"]=="binary" and r["hits"]==207 for r in rows)
    csv_file(RESULTS/"opening-followup.csv",rows)
    print("Reproduced the opening and compared disjoint users and candidate sets.",flush=True)


if __name__=="__main__": main()
