"""Development stress test. All input roles and choices are in tail-development.md."""
import argparse
import csv
from functools import cache
import hashlib
from itertools import combinations, product
from math import comb, log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.special import betaincinv, rel_entr

import tail

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"aggregation"))
import panel

DIGEST="b2070531870e11f441012c533affb9d47f51199429a3997e6334dba146400fea"
N=16384
TRIPLE=np.array(list(combinations(range(10),3)))
A,C,F=TRIPLE.T
CTX=np.array(list(product((-1,1), repeat=2)))
X,Y=CTX.T
ROWS=np.array(list(product((-1,1),repeat=3)))
P=ROWS.prod(axis=1)
DESIGN=np.column_stack((ROWS,P[:,None]*ROWS))
SLACK=1e-9
SIZES=(2,4,8,16,32,64)


def read():
    assert hashlib.sha256((panel.ROOT/"jester-1.npy").read_bytes()).hexdigest()==DIGEST
    x=(2*panel.panel(1)-1).astype(np.int64)
    assert x.shape==(24953,10)
    x=x[np.random.default_rng(20261201).permutation(len(x))]
    return x[:N],x[N:]


def low(x,n):
    d=x.shape[1]
    sums=x.reshape(-1,n,d).sum(axis=1)
    products=np.einsum("bhi,bhj->bij",x.reshape(-1,n,d),x.reshape(-1,n,d))
    return np.concatenate([sums[:,TRIPLE],products[:,C,F,None],products[:,A,F,None],
                            products[:,A,C,None]],axis=2)


def high(x):
    return x[:,TRIPLE].prod(axis=2).mean(axis=0)


def controls(x):
    z=(x+1)/2
    gram=z.T@z/len(z)
    prob,err=panel.fit_maxent(gram)
    assert err<1e-6
    return ((2*panel.space(10)-1)[:,TRIPLE].prod(axis=2).T@prob),gram


def homogeneous(x,n,gram,mean):
    z=(x+1)/2
    groups=z.reshape(-1,n,10)
    counts=groups.sum(axis=1)
    assert np.array_equal(counts.sum(axis=0)/len(x),gram.diagonal())
    return 8*panel.tag3(gram,counts,n)-1-mean.sum(axis=1)


def feasible(means,uncertainty=0.):
    # P(row)=(1 + low . psi(row) + parity(row)*T)/8
    base=1+means@DESIGN.T
    left=np.maximum(-base[...,P>0].min(axis=-1)-6*uncertainty,-1)
    right=np.minimum(base[...,P<0].min(axis=-1)+6*uncertainty,1)
    return left,right


def pooled_radius(B,regime):
    return sqrt(2*log(2*(6 if regime=="per" else 55)/.025)/B)+SLACK


def cell(mean):
    off=mean[:,2,None]+X*mean[:,4,None]+Y*mean[:,3,None]
    den=1+X*mean[:,0,None]+Y*mean[:,1,None]+X*Y*mean[:,5,None]
    return off,den


def point(mean,t):
    off,_=cell(mean)
    return np.where(t>=-1e-10,1,-1),np.where((off+X*Y*t[:,None])/4>=-1e-10,1,-1)


def mass(x):
    mean=low(x,len(x))[0]/len(x)
    t=high(x)
    off,den=cell(mean)
    return t,den/4,(off+X*Y*t[:,None])/4


def edges(c):
    # Construct an envelope using rational points, then round only when inverting.
    vertex=[]
    for j,value in enumerate(c):
        while len(vertex)>1:
            i,a=vertex[-2]
            k,b=vertex[-1]
            if (b-a)*(j-k)<(value-b)*(k-i):
                break
            vertex.pop()
        vertex.append((j,value))
    return vertex


@cache
def elevated(n,k,D=1024):
    # All weights share the common denominator 2**n * choose(D,n).
    numerators=[int(tail.tails(j,k)*2**n) for j in range(n+1)]
    den=comb(D,n)*2**n
    a=[]
    for i in range(D+1):
        a.append(sum(comb(i,j)*comb(D-i,n-j)*numerators[j]
                     for j in range(max(0,n-D+i),min(i,n)+1)))
    small=tail.hull(n,k)
    result=tuple((i/D,v/den) for i,v in edges(a))
    assert result[0]==(0.,0.) and all(y[1]>=x[1] for x,y in zip(result,result[1:]))
    grid=np.arange(D+1)/D
    s0=np.interp(grid,[i/n for i,v in small],[float(v) for i,v in small])
    s1=np.interp(grid,*zip(*result))
    assert np.min(s1-s0)>-1e-12
    return result


def tail_upper(phat,n,k,strong):
    p=np.minimum(1.,phat+1e-12)
    if strong and k==n:
        return np.minimum(1.,2*(p/2)**(1/n)+SLACK)
    hull=elevated(n,k) if strong else [(i/n,float(v)) for i,v in tail.hull(n,k)]
    xx,yy=zip(*hull)
    return np.minimum(1.,np.interp(p,yy,xx)+SLACK)


def cp(x,B,err):
    p=betaincinv(np.minimum(B,x+1),np.maximum(1,B-x),1-err)
    return np.where(x==B,1.,p)


def kl_upper(x,B,err):
    y=np.minimum(x,1.-1e-15)
    lo=y.copy()
    hi=np.ones_like(y)
    for _ in range(50):
        mid=(hi+lo)/2
        val=rel_entr(y,mid)+rel_entr(1-y,1-mid)
        above=B*val>log(1/err)
        hi=np.where(above,mid,hi)
        lo=np.where(above,lo,mid)
    return np.minimum(hi+SLACK,1.)


def intervals(sums,n,regime):
    B=len(sums)
    m=sums.sum(axis=0)/(B*n)
    k=tail.common_threshold(n,B)
    err=.025/(2 if regime=="per" else 240)
    w=pooled_radius(B,regime)
    lower,upper=feasible(m,w)
    bits=(B*n).bit_length()
    result={"pooled":(lower,upper,0)}
    d=np.stack(((sums[:,:,0]-sums[:,:,3])//2,(sums[:,:,0]+sums[:,:,3])//2))
    hits=(np.abs(d)>=k).sum(axis=1)
    u=cp(hits,B,err)
    for name in ("tail","elevated","square"):
        if name=="square":
            raw=(d**2).mean(axis=1)/n**2
            inv=kl_upper(raw,B,err)*n
            extra=2*len(A)*(B*n*n).bit_length()
        else:
            inv=tail_upper(u,n,k,name=="elevated")
            extra=2*len(A)*B.bit_length()
        result[name]=(1-2*inv[0],2*inv[1]-1,extra)
    lo,hi=feasible(sums/n)
    if n==2:
        assert np.array_equal(lo,hi)
    radius=sqrt(2*log(1/err)/B)+SLACK
    result["groups"]=(lo.mean(axis=0)-radius,hi.mean(axis=0)+radius,2*len(A)*bits)
    out={}
    for name,(L,U,b) in result.items():
        L=np.maximum(lower,L)
        U=np.minimum(upper,U)
        good=L<=U
        # On an empty intersection the fallback applies to all four contexts.
        out[name]=(np.where(good,L,-1),np.where(good,U,1),np.where(good,w,2.)[:,None],
                   b,int((~good).sum()))
    return out


def use_interval(mean,L,U,w):
    direction=np.where(L>0,1,np.where(U<0,-1,0))
    off,den=cell(mean)
    p,q=X*Y*L[:,None],X*Y*U[:,None]
    left=off+np.minimum(p,q)-3*w
    right=off+np.maximum(p,q)+3*w
    local=np.where(den<=3*w,0,np.where(left>0,1,np.where(right<0,-1,0)))
    return direction,local


def score(d,c,ref,test):
    old,oldact=ref
    t,m,j=test
    new=np.where(d,d,old)
    act=np.where(c,c,oldact)
    return dict(
        decided=int((d!=0).sum()),against_eval=int((d*t< -1e-10).sum()),
        correct_strict=int((d*t>1e-10).sum()),
        changes=int((new!=old).sum()),gain_1k=float(500*((new-old)*t).mean()),
        cells=int((c!=0).sum()),cell_mass=float((m*(c!=0)).sum()/len(A)),
        contrary_cells=int((c*j< -1e-10).sum()),
        contrary_mass=float((m*(c*j< -1e-10)).sum()/len(A)),
        changed_cells=int((act!=oldact).sum()),
        request_changes=float((m*(act!=oldact)).sum()/len(A)),
        hit=float(.5+.5*(j*act).sum()/len(A)),
        conditional_gain_1k=float(500*(j*(act-oldact)).sum()/len(A)))


def run():
    x,z=read()
    mean=low(x,len(x))[0]/len(x)
    triple=high(x)
    fitted,gram=controls(x)
    ref=point(mean,fitted)
    test=mass(z)
    for n in SIZES:
        B=N//n
        for rep in range(16):
            shuffled=x[np.random.default_rng([981315,n,rep]).permutation(len(x))]
            sums=low(shuffled,n)
            assert np.array_equal(sums.sum(axis=0)/N,mean)
            tag=homogeneous(shuffled,n,gram,mean)
            info=dict(n=n,B=B,threshold=tail.common_threshold(n,B),rep=rep,
                      pooled_bits=55*N.bit_length())
            for name,levels,bits in (("ME10",fitted,0),("full",triple,120*N.bit_length()),
                                     ("homogeneous",tag,120*(n**3*B).bit_length()+45*(n*n*B).bit_length())):
                yield dict(**info,regime="point",method=name,extra_bits=bits,
                           **score(*point(mean,levels),ref,test),conflicts="",width="",
                           train_covered="",eval_covered="")
            for regime in ("per","family"):
                out=intervals(sums,n,regime)
                for name,(L,U,w,b,fail) in out.items():
                    yield dict(**info,regime=regime,method=name,extra_bits=b,
                               **score(*use_interval(mean,L,U,w),ref,test),conflicts=fail,
                               width=float((U-L).mean()),train_covered=int(((L<=triple)&(triple<=U)).sum()),
                               eval_covered=int(((L<=test[0])&(test[0]<=U)).sum()))


def average(rows):
    for n in SIZES:
        for template in [z for z in rows if z["n"]==n and z["rep"]==0]:
            same=[r for r in rows if r["n"]==n and r["regime"]==template["regime"]
                  and r["method"]==template["method"]]
            assert len(same)==16
            result=template.copy()
            del result["rep"]
            for k in list(template)[7:]:
                if template[k]!="":
                    result[k]=float(np.mean([r[k] for r in same]))
            yield result


def write(rows,path):
    with path.open("w") as stream:
        writer=csv.DictWriter(stream,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:f"{v:.12g}" if isinstance(v,float) else v for k,v in row.items()})


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    a=list(run())
    args.out.mkdir(exist_ok=True,parents=True)
    write(a,args.out/"development-repeats.csv")
    write(list(average(a)),args.out/"development.csv")
