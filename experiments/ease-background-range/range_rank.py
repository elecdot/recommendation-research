"""Build unchanged EASE score components, then rank finite rules or exact ordered limits."""
import ctypes
from itertools import groupby
from os import getpid
import subprocess

import numpy as np
from workspace import CACHE, HERE, digest


def kernel():
    src = HERE/"range_rank.cpp"
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE/f"rank-{digest(src)[:16]}.so"
    if not path.exists():
        temp = path.with_suffix(f".{getpid()}.so")
        subprocess.run(["c++", "-O3", "-ffp-contract=off", "-std=c++17", "-fopenmp", "-shared",
                        "-fPIC", str(src), "-o", str(temp)], check=True)
        temp.replace(path)
    func = ctypes.CDLL(str(path)).score_rules
    func.argtypes = [ctypes.c_int]*6 + [ctypes.c_void_p]*11
    func.restype = None
    return func


def plan(rules):
    order = np.array(sorted(range(len(rules)), key=lambda i: rules[i]), dtype=np.int32)
    ac, offsets = [], [0]
    for pair, group in groupby((rules[i] for i in order), key=lambda r:r[:2]):
        ac.extend(pair)
        offsets.append(offsets[-1]+sum(1 for _ in group))
    return (np.array(ac, np.float64), np.array(offsets, np.int32),
            np.array([rules[i][2] for i in order], np.float64), np.argsort(order))


def block(func, x, features, cutoffs, limit):
    p,e,z,r,y = features
    ac,offsets,bs,inv = x
    cutoffs = np.array(cutoffs, np.int32)
    assert p.shape == e.shape == z.shape == r.shape == y.shape
    assert all(v.flags.c_contiguous for v in (*features,ac,offsets,bs))
    assert y.dtype == np.int8 and all(v.dtype==np.float32 for v in features[:4])
    out=np.empty((len(y),len(bs),len(cutoffs)),np.float64)
    ray=np.empty_like(out) if limit else out
    args=(cutoffs,p,e,z,r,y,ac,offsets,bs,out,ray)
    func(*y.shape,len(offsets)-1,len(bs),len(cutoffs),int(limit),*(a.ctypes.data for a in args))
    return (out[:,inv,:],ray[:,inv,:]) if limit else (out[:,inv,:],)


def components(sc, fold, table, scale):
    for start in range(0, len(fold.sample), 32):
        end=min(len(fold.sample),start+32)
        h=fold.h[start:end]
        hw=h[:,sc.warm]
        p=(h@sc.positive).toarray(order="C");m=(h@sc.negative).toarray(order="C")
        e=np.ascontiguousarray((hw@sc.octave_hist.T).toarray()@sc.mean)
        profile=(hw@sc.degree_hist.T).toarray()
        def projected(s):
            f=profile@np.asarray(s*table,np.float32)
            v=np.zeros_like(p);v[:,sc.warm]=f[:,sc.codes]
            return v
        yield p,e,projected(scale),np.ascontiguousarray(m-e),fold.labels(start,end),m,projected(1.)


def evaluate(sc,fold,table,scale,rules,*,limit=False,native=False,ks=(100,),user=False):
    fn=kernel();x=plan(rules)
    totals=[[] for _ in range(1+int(limit))]
    for p,e,z,d,y,m,n in components(sc,fold,table,scale):
        part=block(fn,x,(p,e,n,np.ascontiguousarray(m-n),y) if native else (p,e,z,d,y),ks,limit)
        for i,v in enumerate(part):totals[i].append(v)
    return tuple(x if user else x.mean(0) for x in (np.concatenate(v) for v in totals))


def verify():
    rng=np.random.default_rng(60112)
    p,e,z,r=(rng.integers(-4,5,size=(7,119)).astype(np.float32) for _ in range(4))
    y=rng.choice(np.array([-2,0,1],np.int8),size=p.shape,p=[.07,.68,.25])
    rr=[(a,c,b) for a in [-8,0,1] for c in [-2,0,16] for b in [4,-2,.25,1.75,0,2,3]]
    ks=(7,20)
    for limit in (False,True):
        out=block(kernel(),plan(rr),(p,e,z,r,y),ks,limit)
        for u in range(len(p)):
            cand=np.flatnonzero(y[u]!=-2)
            for j,(a,c,b) in enumerate(rr):
                g=(0 if limit else p[u])+a*e[u]+c*z[u]+b*r[u]
                for t in range(len(out)):
                    order=cand[np.lexsort((cand,-p[u,cand],-g[cand]))] if t else cand[np.lexsort((cand,-g[cand]))]
                    for col,k in enumerate(ks):
                        w=1/np.log2(np.arange(k)+2)
                        v=((y[u,order[:k]]==1)*w).sum()/w[:min(k,(y[u]==1).sum())].sum()
                        np.testing.assert_allclose(out[t][u,j,col],v,atol=1e-13,rtol=0)
    print("Bounded ranking agrees with exhaustive stable sorting for finite and both limit orders.")


if __name__=="__main__":
    verify()
