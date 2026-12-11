"""Describe finite rule units on screening histories alone; never use relevance labels."""
import numpy as np
from range_rank import components


class Histories:
    def __init__(self,h):
        self.h=h;self.sample=range(h.shape[0])

    def labels(self,start,end):
        part=self.h[start:end]
        mask=np.zeros(part.shape,np.int8);mask[part.nonzero()]=-2
        return mask


def top100(ids,v):
    cut=np.partition(v,len(v)-100)[-100]
    higher=ids[v>cut]
    return np.r_[higher,ids[v==cut][:100-len(higher)]]


def measure_scale(sc,h,table,scale,lock):
    selected={"old":{"degree":lock["old"]["degree_null"],"full":lock["old"]["plus_observed_residual"]}}|lock["sets"]
    sums={tag:np.zeros(3) for tag in selected}
    residual_energy=0.;pairs=0;users=0
    for p,e,z,d,known,m,n in components(sc,Histories(h),table,scale):
        raw=np.ascontiguousarray(m-n)
        scores={tag:p+np.float32(fs["degree"][0])*e+np.float32(fs["degree"][1]*scale)*n for tag,fs in selected.items()}
        for u in range(len(p)):
            ids=np.flatnonzero(known[u]!=-2)
            r=raw[u,ids].astype(float);r-=r.mean()
            residual_energy+=np.dot(r,r);pairs+=len(ids);users+=1
            orig=scores["old"][u,ids].astype(float);oldtop=top100(ids,orig);orig-=orig.mean()
            for tag,s in scores.items():
                v=s[u,ids].astype(float)
                overlap=len(np.intersect1d(oldtop,top100(ids,v),assume_unique=True))/100
                v-=v.mean();sums[tag]+=(np.dot(v,v),np.dot(v,orig),overlap)
    rms_d=np.sqrt(residual_energy/pairs)
    out=[]
    for tag,(ss,cross,overlap) in sums.items():
        rms=np.sqrt(ss/pairs);b=selected[tag]["full"][2]
        out.append(dict(setting=lock["setting"],choice=tag,users=users,eligible_user_item_pairs=pairs,
                   rms_off=rms,rms_native_residual=rms_d,full_beta=b,signed_switch_to_off=b*rms_d/rms,
                   off_cosine_with_old=cross/np.sqrt(ss*sums["old"][0]),top100_overlap_with_old=overlap/users))
    return out
