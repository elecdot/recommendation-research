"""After evaluation, compare retaining counts with coding the frozen actions."""
import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

import moments as m
import study as s
from trades import interaction


def rank(positions):
    a = list(map(int, positions))
    assert a == sorted(set(a)) and all(t>=0 for t in a)
    return sum(comb(x, j+1) for j, x in enumerate(a))


def restore(value, n, k):
    """Colexicographic unranking by a descending binomial expansion."""
    assert 0 <= value < comb(n,k)
    out = []
    for i in range(k,0,-1):
        hi=n-1
        while comb(hi,i) > value:
            hi-=1
        value-=comb(hi,i)
        out.append(hi)
        n=hi
    assert value==0
    return np.array(out[::-1],dtype=int)


C = np.tile([1,-1,-1,1],3)


def permutation(gram,n):
    """Order of signed cells as the common third moment increases, from public data."""
    assert 4e-10*(n+1) < .5
    a,b=m.unpack(n,gram)
    out = []
    for t,(i,j) in enumerate(m.OBS):
        target,x,y=m.BLOCK[:,t],m.BLOCK[:,i],m.BLOCK[:,j]
        for u,v in m.CONTEXT:
            out.append(-u*v*(a[target]+u*b[target,x]+v*b[target,y]))
    # At a tied unsmoothed boundary the +uv oriented cell changes first.
    sort_key=2*np.stack(out,axis=1)+(C<0)
    return np.argsort(sort_key,axis=1,kind="stable")


def levels(tab):
    return (tab.reshape(m.NB,12)*C>0).sum(axis=1)


def expand(level,perm):
    assert (level>=0).all() and (level<=12).all()
    oriented=np.where(np.argsort(perm,axis=1)<level[:,None],1,-1)
    return (oriented*C).reshape(m.NB,3,4)


def capacity(k,d):
    return comb(m.NB,k)*(comb(d-1,k-1) if k else 1)*(2**k)


def pack(base,target):
    """Header has 12+16 bits. All payload lengths are inferred from the header."""
    diff=levels(target)-levels(base)
    ids=np.flatnonzero(diff)
    sizes=abs(diff[ids])
    k,d=len(ids),int(sizes.sum())
    assert int((target!=base).sum())==d
    header=f"{k:012b}{d:016b}"
    if k==0:
        return header
    comp=rank(sizes.cumsum()[:-1]-1)
    ways=comb(d-1,k-1)
    payload=rank(ids)*ways+comp
    for z in diff[ids]:
        payload=2*payload+int(z>0)
    width=(capacity(k,d)-1).bit_length()
    assert payload<capacity(k,d)
    return header+format(payload,f"0{width}b")


def unpack(blob,base,perm):
    k,d=int(blob[:12],2),int(blob[12:28],2)
    assert (not k and not d) or (1<=k<=m.NB and k<=d<=12*k)
    assert len(blob)==28+(capacity(k,d)-1).bit_length()
    if k==0:
        return base.copy()
    payload=int(blob[28:],2)
    coded,sgn=divmod(payload,2**k)
    active,comp=divmod(coded,comb(d-1,k-1))
    ids=restore(active,m.NB,k)
    cuts=restore(comp,d-1,k-1)+1
    size=np.diff(np.r_[0,cuts,d])
    direction=np.array([1 if ch=="1" else -1 for ch in format(sgn,f"0{k}b")])
    new=levels(base)
    new[ids]+=size*direction
    return expand(new,perm)


def exercise():
    for n in range(1,11):
        for k in range(n+1):
            for sub in combinations(range(n),k):
                assert tuple(restore(rank(sub),n,k))==sub
    rng=np.random.default_rng(883701)
    perm=np.argsort(rng.normal(size=(m.NB,12)),axis=1)
    for k in [0,1,2,315,663,3150]:
        origin=rng.integers(0,13,m.NB)
        new=origin.copy()
        ix=rng.permutation(m.NB)[:k]
        new[ix]=(origin[ix]+rng.integers(1,13,k))%13
        a,b=expand(origin,perm),expand(new,perm)
        assert np.array_equal(unpack(pack(a,b),a,perm),b)


def results(actions,gram,n):
    perm=permutation(gram,n)
    base=actions["me6"]
    assert np.array_equal(base,expand(levels(base),perm))
    res={}
    for k in ("full",*s.LISTS):
        a=actions[k]
        moved=(a!=base).sum(axis=(1,2))
        assert np.array_equal(abs(interaction(a).sum(axis=1)-interaction(base).sum(axis=1)),moved)
        stream=pack(base,a)
        decoded=unpack(stream,base,perm)
        assert np.array_equal(a,decoded)
        assert s.digest(decoded>0)==s.digest(a>0)
        d=int(moved.sum())
        res[k]=dict(active=int((moved>0).sum()),changed=d,
                    raw_flips_bits=16+(comb(m.NQ*4,d)-1).bit_length(),
                    switch_bits=len(stream),decisions=s.digest(decoded>0))
    return dict(n=n, list_size=s.K, fixed_list_action_bits=(comb(m.NB,s.K)*13**s.K-1).bit_length(),
                list_plus_counts=s.costs()["identities"]+s.costs()["supplement_counts"],
                header=28, tests=res)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--private",type=Path,default=s.ROOT/"fitted")
    cli.add_argument("--out",type=Path)
    args=cli.parse_args()
    exercise()
    p,g=s.resume("gate",args.private,Path(__file__).parent)
    x=s.cohort("T")
    answer=results(p,m.table(x),len(x))
    for name,entry in answer["tests"].items():
        assert entry["decisions"]==g["digests"][name]
        print(name,entry["active"],entry["changed"],entry["switch_bits"])
    if args.out:
        args.out.write_text(json.dumps(answer,indent=2,allow_nan=False)+"\n")
