"""Directly sort every catalog item for a fixed sample of two locked assessment settings."""
import numpy as np
from assess import checked
from range_rank import components
from settings import fold_for,load_model
from workspace import CACHE,CUTS,OUT,write_rows


def check(setting):
    lock=checked(setting);sc,table,scale=load_model(setting)
    fold=fold_for(setting,"assessment")
    users=np.sort(np.random.default_rng(202612129).choice(len(fold.sample),32,replace=False))
    # Preserve the historical matrix multiplication batches before changing the
    # rank algorithm. Otherwise near ties can reflect a different BLAS reduction.
    selected=[[] for _ in range(7)];begin=0
    for block in components(sc,fold,table,scale):
        end=begin+len(block[0]);take=users[(users>=begin)&(users<end)]-begin
        if len(take):
            for parts,arr in zip(selected,block):parts.append(arr[take])
        begin=end
    p,e,z,r,labels,m,n=[np.concatenate(parts) for parts in selected]
    cases={}
    for tag in ("finite","formula","tail"):
        d,f=lock["sets"][tag]["degree"],lock["sets"][tag]["full"]
        for i,b in enumerate((0.,f[2])):
            cases[(tag+"_native",i)]=(p+np.float32(d[0])*e+np.float32(d[1]*scale)*n+np.float32(b)*(m-n),False)
        for i,(a,c,b) in enumerate((d,f)):
            cases[(tag+"_models",i)]=(p+np.float32(a)*e+np.float32(c)*z+np.float32(b)*r,False)
    for tag,fs in lock["limits"].items():
        for i,key in enumerate(("degree","full")):
            a,c,b=fs[key]
            cases[("limit_"+tag+"_models",i)]=(a*e.astype(float)+c*z.astype(float)+b*r.astype(float),tag=="ray")
    w=1/np.log2(np.arange(500)+2)
    rows=[]
    with np.load(CACHE/setting/"assessment-events.npz") as stored:
        for (name,side),(g,ray) in cases.items():
            expected=stored[name][side,users];direct=[]
            for u in range(len(users)):
                eligible=np.flatnonzero(labels[u]!=-2)
                ix=(np.lexsort((eligible,-p[u,eligible],-g[u,eligible])) if ray
                    else np.lexsort((eligible,-g[u,eligible])))
                top=eligible[ix[:500]];hits=(labels[u,top]==1)*w
                total=(labels[u]==1).sum()
                direct.append([hits[:k].sum()/w[:min(k,total)].sum() for k in CUTS])
            error=np.max(abs(np.array(direct)-expected),axis=0)
            assert np.max(error)<1e-10, (setting,name,side,error)
            for k,v in zip(CUTS,error):
                rows.append(dict(setting=setting,contrast=name,side=side,users=len(users),k=k,max_abs_error=v))
    return rows


if __name__=="__main__":
    rows=check("yelp-pilot")+check("world-007")
    write_rows(OUT/"sort-check.csv",rows)
    print("Direct full sorts matched both models and both switches:",max(r["max_abs_error"] for r in rows))
