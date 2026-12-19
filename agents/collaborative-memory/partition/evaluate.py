"""Fixed-file decision and cost experiment from plan.md (71c8e3b).

The lower-level projection routines use only the grouped Gram matrices
and sizes. The sample comparator uses only its designated rows and
global Gram. Oracle and aggregate quality summaries use full rows.
"""
from argparse import ArgumentParser
import csv
from functools import lru_cache
from itertools import combinations
from math import log, prod
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"aggregation"))
from panel import ising, panel, triples  # noqa: E402


SEED=401598
ALPHA=.05
D=10
TRI=triples(D)
TRIPLES=TRI.shape[1]
LOOKUP={tuple(p):j for j,p in enumerate(TRI.T)}
PAIRS=tuple(combinations(range(D),2))
REST=np.array([[x for x in range(D) if x not in pair] for pair in PAIRS])
IDS=np.array([[LOOKUP[tuple(sorted((a,b,y)))] for y in rest]
              for (a,b),rest in zip(PAIRS, REST, strict=True)])
SIG=np.array([1,-1,-1,1],dtype=np.int64)
GROUPS=(8,16,32,64,128,256,512,1024)
TOL=1e-6


def gamma(m):
    """Lee and Kim exchangeable Hoeffding factor for a population of size m."""
    m=int(m)
    if m<=1:
        return 1.
    return _gamma(m)


@lru_cache(None)
def _gamma(m):
    s=m//2
    h=np.arange(m-s,m,dtype=float)
    return float((1/(h*h)).sum())*m*(m-s)/s


def grouped(x,g):
    n=len(x)
    small,r=divmod(n,g)
    sizes=np.full(g,small,dtype=np.int64)
    sizes[:r]+=1
    mats=[]
    for start,stop,w in ((0,r*(small+1),small+1),(r*(small+1),n,small)):
        if stop==start:
            continue
        a=x[start:stop].reshape(-1,w,D)
        mats.append(a.transpose(0,2,1)@a)
    return np.concatenate(mats),sizes


def triple_counts(x):
    # Exact small integers. bfloat and moment fitting play no role.
    return np.einsum("ij,ij,ij->j",x[:,TRI[0]],x[:,TRI[1]],x[:,TRI[2]],
                     dtype=np.int64,casting="safe")


def feasible(g, n):
    """Exact extrema for each separate triple given low-order counts."""
    i,j,k=TRI
    a,b,c=g[...,i,i],g[...,j,j],g[...,k,k]
    ab,ac,bc=g[...,i,j],g[...,i,k],g[...,j,k]
    lo=np.maximum(0,np.maximum(ab+ac-a,np.maximum(ab+bc-b,ac+bc-c)))
    hi=np.minimum(np.minimum(ab,ac),np.minimum(bc,np.asarray(n)[...,None]-a-b-c+ab+ac+bc))
    if np.any(lo>hi):
        raise AssertionError("inconsistent pair counts")
    return lo,hi


def cells(g, n, a, b, candidates):
    """Rows of m and k0 are in order 00,01,10,11."""
    ab=g[:,a,b]
    first=g[:,a,a]
    second=g[:,b,b]
    m=np.column_stack((n-first-second+ab,second-ab,first-ab,ab))
    z=g[:,candidates,candidates]
    ac,bc=g[:,a,candidates],g[:,b,candidates]
    base=np.stack((z-ac-bc,bc,ac,np.zeros_like(z)),axis=1)
    return m,base


def oriented(m, base, alpha, inflation):
    """Unbiased estimates for every target sharing these input counts.

    Return None for a globally empty stratum or zero slope. A global
    empty stratum fixes the entire table via the deterministic range.
    """
    total=m.sum(axis=0)
    if total.min()==0:
        return None
    v=np.array([gamma(t) for t in total]) if inflation=="lee" else np.full(4,2.)
    q=1/(total*v)
    d=q.sum()
    missing=m==0
    full=~missing.any(axis=1)
    inv=1./(np.maximum(m,1)*v)
    scale=full/inv.sum(axis=1)
    eta=scale.sum()
    lam=1-d*eta
    if lam<=1e-10:
        return None
    # At lambda 1 all local tables already have an empty stratum.
    # For an empty group cell c, h_g = -sign_c * base_gc.
    coeff=scale[:,None]*inv
    incomplete=np.where(~full)[0]
    coeff[incomplete,missing[incomplete].argmax(axis=1)]=1.
    weights=SIG[None,:]*(eta*q[None,:]-coeff)
    point=np.einsum("ij,ijk->k",weights,base)/lam
    width=np.sqrt(max(0.,(1-lam)*log(2/alpha)/(2*d*lam)))
    return point,width,lam


def intersect(lo,hi,point,low,high):
    left=np.maximum(lo,np.ceil(low-TOL)).astype(np.int64)
    right=np.minimum(hi,np.floor(high+TOL)).astype(np.int64)
    bad=left>right
    return (np.where(bad,lo,left),np.where(bad,hi,right),
            np.clip(point,lo,hi),int(bad.sum()))


def project(g,n,inflation="lee",alpha=ALPHA):
    rawlo,rawhi=feasible(g,n)
    lo,hi=rawlo.sum(axis=0),rawhi.sum(axis=0)
    lower=lo.astype(float)
    upper=hi.astype(float)
    values=np.zeros(TRIPLES)
    valid=np.zeros(TRIPLES,dtype=int)
    lambdas=[]
    for pair,(a,b) in enumerate(PAIRS):
        m,base=cells(g,n,a,b,REST[pair])
        out=oriented(m,base,alpha/(3*TRIPLES),inflation)
        if out is None:
            continue
        center,rad,lam=out
        ix=IDS[pair]
        lower[ix]=np.maximum(lower[ix],center-rad)
        upper[ix]=np.minimum(upper[ix],center+rad)
        values[ix]+=center
        valid[ix]+=1
        lambdas.append(lam)
    estimate=np.divide(values,valid,out=(lo+hi)/2.,where=valid>0)
    a,b,h,conflict=intersect(lo,hi,estimate,lower,upper)
    return a,b,h,conflict,float(np.mean(lambdas)) if lambdas else 0.,lo,hi


def partial_sample(xsub,global_counts,n):
    """Infer the unsampled triples using low-order totals and the observed sample."""
    r=len(xsub)
    h=triple_counts(xsub)
    if r==n:
        return h,h,h,0
    if not 0<r<n:
        raise ValueError("expected nonempty sample of at most N rows")
    residual=global_counts-xsub.T@xsub
    lo,hi=feasible(residual,n-r)
    lo+=h
    hi+=h
    i,j,k=TRI
    codes=2*xsub-1
    signed=triple_counts(codes)
    g=global_counts
    point=(n/r*signed+4*(g[i,j]+g[i,k]+g[j,k])-2*(g[i,i]+g[j,j]+g[k,k])+n)/8
    width=np.sqrt(gamma(n)*n*(n-r)*log(2*TRIPLES/ALPHA)/(32*r))
    return intersect(lo,hi,point,point-width,point+width)


class Scorer:
    def __init__(self, x):
        self.n=len(x)
        self.full=x.T@x
        self.h=triple_counts(x)
        sizes=[]
        bases=[]
        for pair,(a,b) in enumerate(PAIRS):
            m,base=cells(self.full[None],np.array([self.n]),a,b,REST[pair])
            sizes.append(m[0])
            bases.append(base[0])
        self.sizes=np.stack(sizes)
        self.base=np.stack(bases)
        self.scale=self.n*len(PAIRS)
        self.truth=self.scores(self.h)
        self.best=self.truth.argmax(axis=2)
        self.optimum=float(self.truth.max(axis=2).sum())/self.scale
        assert self.sizes.sum()==self.scale
        assert (self.truth>=0).all() and (self.truth<=self.sizes[:,:,None]).all()

    def scores(self,h):
        return self.base+SIG[None,:,None]*h[IDS][:,None,:]

    def evaluate(self,lo,hi,point,conflict=0,lam=None):
        assert (lo<=hi).all()
        x,y=self.scores(lo),self.scores(hi)
        lower,upper=np.minimum(x,y),np.maximum(x,y)
        action=self.scores(point).round(7).argmax(axis=2)
        def chosen(mat,j):
            return np.take_along_axis(mat,j[:,:,None],axis=2)[:,:,0]
        def other_best(mat,j):
            m=mat.copy()
            np.put_along_axis(m,j[:,:,None],-1,axis=2)
            return m.max(axis=2)
        # Certify an optimum, a particular tie-break, and the reported
        # point choice separately. A lower-endpoint tie can hide a winner.
        best_upper=upper.max(axis=2,keepdims=True)
        second_upper=np.partition(upper,-2,axis=2)[:,:,-2:-1]
        rival=np.where(upper==best_upper,second_upper,best_upper)
        can_win=lower>=rival
        earlier=np.maximum.accumulate(np.concatenate(
            [np.full_like(upper[:,:,:1],-1),upper[:,:,:-1]],axis=2),axis=2)
        smallest=can_win & (lower>earlier)
        guaranteed=can_win.any(axis=2)
        pinned=smallest.any(axis=2)
        actual=chosen(can_win,action)
        sure=can_win.argmax(axis=2)
        coverage=bool(np.all((lo<=self.h)&(self.h<=hi)))
        risk=np.maximum(0,other_best(upper,action)-chosen(lower,action)).sum()/self.scale
        hit=chosen(self.truth,action).sum()/self.scale
        candidate=upper>=lower.max(axis=2,keepdims=True)
        missing=~chosen(candidate,self.best)
        length=(prod(map(int,candidate.sum(axis=2).flat))-1).bit_length()
        oracle_bits=1+(540 if missing.any() else length)
        # Per-file enumeration, never export the argmax addresses.
        if coverage:
            assert not np.any(missing)
            assert risk+1e-12>=self.optimum-hit
            assert np.all(chosen(self.truth,sure)[guaranteed]==self.truth.max(axis=2)[guaranteed])
            assert np.all(smallest.argmax(axis=2)[pinned]==self.best[pinned])
        return dict(all_covered=int(coverage),coverage=np.mean((lo<=self.h)&(self.h<=hi)),
                    conflict=conflict,mean_slope=lam if lam is not None else "",
                    singleton=np.mean(lo==hi),width=(hi-lo).mean()/self.n,
                    rmse=np.sqrt(np.mean((point-self.h)**2))/self.n,
                    advised_certified=self.sizes[guaranteed].sum()/self.scale,
                    smallest_certified=self.sizes[pinned].sum()/self.scale,
                    selected_certified=self.sizes[actual].sum()/self.scale,
                    hit=hit,oracle=self.optimum,regret=self.optimum-hit,
                    regret_upper=risk,shortlist_bits=length,escape=int(missing.any()),
                    exact_bits_with_flag=oracle_bits)


def fixed(ordinal):
    x=panel(ordinal).astype(np.int64)
    assert len(x)=={2:23494,3:24904}[ordinal]
    score=Scorer(x)
    lo,hi=feasible(score.full,score.n)
    pred,err=ising(score.full/score.n)
    row=score.evaluate(lo,hi,pred*score.n)
    row["maxent_moment_error"]=err
    return x,score,row


def run(ordinal,reps):
    x,score,baseline=fixed(ordinal)
    n=score.n
    rows=[]
    for b in GROUPS:
        g=n//b
        for rep in range(reps):
            rng=np.random.default_rng([SEED,ordinal,b,rep])
            permuted=x[rng.permutation(n)]
            gram,sizes=grouped(permuted,g)
            assert np.array_equal(gram.sum(axis=0),score.full)
            # One largest group, placed first, is reconstructed by subtraction.
            cost=55*sum(int(t).bit_length() for t in sizes[1:])
            r=min(n,cost//10)
            a,h,point,conflict,lam,lo,hi=project(gram,sizes)
            residual,cap,raw,fail=partial_sample(permuted[:r],score.full,n)
            results={"deterministic":score.evaluate(lo,hi,(lo+hi)/2),
                     "project":score.evaluate(a,h,point,conflict,lam),
                     "sample":score.evaluate(residual,cap,raw,fail)}
            for method,out in results.items():
                rows.append(dict(volume=ordinal,nominal=b,groups=g,profiles=n,rep=rep,
                                 method=method,available_bits=cost,sample_rows=r,
                                 used_bits=10*r if method=="sample" else cost,**out))
        print("volume",ordinal,"nominal",b,"done",flush=True)
    return dict(volume=ordinal,profiles=score.n,**baseline),rows


def write(path,rows):
    with path.open("w",newline="") as fp:
        writer=csv.DictWriter(fp,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f"{v:.12g}" if isinstance(v,(float,np.floating)) else v
                             for k,v in row.items()})


def summarize(rows):
    by={}
    for row in rows:
        by.setdefault((row["volume"],row["nominal"],row["method"]),[]).append(row)
    for key,group in by.items():
        head={k:group[0][k] for k in ("volume","nominal","method","groups","profiles",
                                      "available_bits","used_bits","sample_rows")}
        head["reps"]=len(group)
        for name in tuple(group[0])[tuple(group[0]).index("all_covered"):]:
            if group[0][name]=="":
                head[name]=head[name+"_se"]=""
                continue
            vals=np.array([float(t[name]) for t in group])
            head[name]=float(vals.mean())
            head[name+"_se"]=float(vals.std(ddof=1)/np.sqrt(len(group))) if len(group)>1 else ""
        yield head


if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--out",type=Path,default=Path("."))
    cli.add_argument("--reps",type=int,default=32)
    args=cli.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    allrows=[]
    baseline=[]
    for volume in (2,3):
        control,rows=run(volume,args.reps)
        baseline.append(control)
        allrows.extend(rows)
    write(args.out/"unpartitioned.csv",baseline)
    write(args.out/"repeats.csv",allrows)
    write(args.out/"summary.csv",list(summarize(allrows)))
