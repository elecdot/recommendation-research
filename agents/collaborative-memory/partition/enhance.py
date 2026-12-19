"""Post-protocol ten-column certificates.

Only integers decide which profile atoms to delete or what count
intervals to certify. Floating point proposes witnesses. Each integer
witness is checked using the released group Gram and public alphabet.
"""

from argparse import ArgumentParser
from itertools import product
from pathlib import Path

import numpy as np

from evaluate import D, TRI, TRIPLES, SEED, fixed, write, grouped, feasible, project, summarize


BINARY = np.array(list(product((0,1),repeat=D)),dtype=np.int64)
SIGNS = np.column_stack((np.ones(len(BINARY),dtype=np.int64),2*BINARY-1))
FIRST,SECOND=np.triu_indices(D)
PHI=np.column_stack((np.ones(len(BINARY),dtype=np.int64),
                     BINARY[:,FIRST]*BINARY[:,SECOND]))
TRIPLE=BINARY[:,TRI[0]]*BINARY[:,TRI[1]]*BINARY[:,TRI[2]]
FACTOR=2**20


def augment(gram,n):
    """Integer Gram matrix for the constant and all signs."""
    totals=np.diag(gram)
    g=np.empty((D+1,D+1),dtype=np.int64)
    g[0,0]=n
    g[0,1:]=g[1:,0]=2*totals-n
    g[1:,1:]=4*gram-2*totals[:,None]-2*totals[None,:]+n
    return g


def support(g):
    # For each proposed v find a direction w violating
    # w' G w >= (v' w)^2. Gram entries have absolute value <= group size.
    # Coefficients are capped to make both sides fit int64.
    if g[0,0]>128:
        raise ValueError("support check is configured for groups of at most 128")
    mat=np.linalg.inv(g+np.eye(D+1)/64)
    c=np.clip(np.rint(4096*mat),-2**18,2**18).astype(np.int64)
    # w = c v. Use the smaller quadratic forms for all 1024 tests.
    # int64 range bound: n * (11**2 * (2**18))**2 < 2**58.
    gg=c.T@g@c
    a=np.sum((SIGNS@c)*SIGNS,axis=1)
    b=np.sum((SIGNS@gg)*SIGNS,axis=1)
    return np.flatnonzero(a*a<=b)


def tighten(gram,n,limit=96):
    lo,hi=feasible(gram,n)
    if np.all(lo==hi):
        return lo,hi,0
    possible=support(augment(gram,n))
    if not len(possible):
        raise AssertionError("empty support")
    if len(possible)>limit:
        return lo,hi,len(possible)
    # Fit a witness for each nonconstant interval as an affine function
    # of published counts. Bound the remainder on the entire candidate set.
    keep=lo<hi
    atoms=PHI[possible]
    target=TRIPLE[possible][:,keep]
    fit=np.linalg.pinv(atoms,rcond=1e-9)@target
    coeff=np.clip(np.rint(FACTOR*fit),-2**28,2**28).astype(np.int64)
    residual=FACTOR*target-atoms@coeff
    counts=np.r_[n,gram[FIRST,SECOND]]
    total=counts@coeff
    # Products use <= 56 terms, each <= 128*2**28 in absolute value.
    lower=-np.floor_divide(-total-n*residual.min(axis=0),FACTOR)
    upper=np.floor_divide(total+n*residual.max(axis=0),FACTOR)
    lo[keep]=np.maximum(lo[keep],lower)
    hi[keep]=np.minimum(hi[keep],upper)
    if (lo>hi).any():
        raise AssertionError("invalid certificate")
    return lo,hi,len(possible)


def full_certificates(gram,sizes):
    lo=np.zeros(TRIPLES,dtype=np.int64)
    hi=lo.copy()
    completed=0
    too_many=0
    for g,n in zip(gram,sizes,strict=True):
        l,u,num=tighten(g,int(n))
        completed+=int(np.array_equal(l,u))
        too_many+=int(num>96)
        lo+=l
        hi+=u
    return lo,hi,completed/len(gram),too_many/len(gram)


def trials(volume,b,reps):
    x,score,_=fixed(volume)
    n=score.n
    g=n//b
    for rep in range(reps):
        rng=np.random.default_rng([SEED,volume,b,rep])
        gram,sizes=grouped(x[rng.permutation(n)],g)
        cost=55*sum(int(t).bit_length() for t in sizes[1:])
        lo,hi,complete,too_many=full_certificates(gram,sizes)
        a,h,point,fail,lam,_,_=project(gram,sizes)
        left,right=np.maximum(a,lo),np.minimum(h,hi)
        conflict=left>right
        left[conflict]=lo[conflict]
        right[conflict]=hi[conflict]
        assert np.all((lo<=score.h)&(score.h<=hi))
        for method,result in (
            ("full_deterministic",score.evaluate(lo,hi,(lo+hi)/2)),
            ("full_project",score.evaluate(left,right,np.clip(point,lo,hi),
                                           fail+int(conflict.sum()),lam))):
            yield dict(volume=volume,nominal=b,groups=g,profiles=n,rep=rep,
                       method=method,available_bits=cost,sample_rows=min(n,cost//10),
                       used_bits=cost,**result,full_groups=complete,skipped_groups=too_many)


if __name__=="__main__":
    cli=ArgumentParser()
    cli.add_argument("--volume",type=int,choices=[2,3],required=True)
    cli.add_argument("--reps",type=int,default=32)
    cli.add_argument("--out",type=Path,default=Path("."))
    args=cli.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    result=[]
    for nominal in (8,16,32,64):
        for row in trials(args.volume,nominal,args.reps):
            result.append(row)
        print(args.volume,nominal,"done",flush=True)
    write(args.out/f"enhanced-{args.volume}.csv",result)
    write(args.out/f"enhanced-summary-{args.volume}.csv",list(summarize(result)))
