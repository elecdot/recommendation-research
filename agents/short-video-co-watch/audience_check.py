"""Test the identity of the historical audience profile on fresh random target outcomes."""

import argparse
import json

import numpy as np
from scipy import sparse

from kuairand_data import (FOLD, HIST, N_ITEMS, N_USERS, RANDOM, RESULTS, Catalog,
                           Profile, first_exposure, logit, rate, read_events, totals)
from paired_results import average, band, upper_bounded, write_rows
from ranking_study import choose, episodes, equal_viewer_weights, fit_logistic, predict


FROZEN = RESULTS.parent/"audience-frozen.json"
MODELS = ("global","length","identity","exposure","feedback")
CONTRASTS = (("exposure","global"),("exposure","stranger"),("exposure","population"),
             ("length","global"),("identity","global"),("feedback","exposure"),
             ("gate20","global"),("gate20","exposure"))


class Audience:
    def __init__(self):
        self.cat = Catalog.load()
        h = read_events(HIST,range(6),20220408,20220421)
        h = h[first_exposure(h.u,h.v)]
        donors = h[FOLD[h.u]<2]
        self.profile = Profile(h,self.cat,reference=donors)
        self.seen = sparse.csr_matrix((np.ones(len(h),bool),(h.u,h.v)),shape=(N_USERS,N_ITEMS))
        self.n, y = totals(donors.v,donors.y,N_ITEMS)
        self.p = rate(self.n,y,donors.y.mean(),12)
        r = read_events(RANDOM,(0,1),20220422,20220426)
        n,y = totals(r.v,r.y,N_ITEMS)
        tag = self.cat.tag
        tn,ty = totals(tag[r.v],r.y,int(tag.max())+1)
        self.q = rate(n,y,rate(tn,ty,r.y.mean(),35)[tag],15)
        # This check needs only the undirected topic audience, with one membership per person.
        ix = first_exposure(donors.u,tag[donors.v])
        e = sparse.csr_matrix((np.ones(len(ix)),(donors.u[ix],tag[donors.v[ix]])),
                              shape=(N_USERS,len(tn)))
        self.topic_n = (e.T@e).toarray()
        self.strangers = self.match_viewers()

    def match_viewers(self):
        p = self.profile
        activity = np.floor(np.log1p(p.user_n)/np.log(1.2)).astype(int)
        past_rate = rate(p.user_n,p.user_y,p.overall,10)
        rank = np.random.default_rng(271828).random(N_USERS)
        partner = np.arange(N_USERS)
        for group in (2,3,4,5):
            for k in np.unique(activity[FOLD==group]):
                ids = np.flatnonzero((FOLD==group)&(activity==k))
                ids = ids[np.lexsort((rank[ids],past_rate[ids]))]
                if len(ids)<2:
                    continue
                n = len(ids) if len(ids)%2==0 else len(ids)-3
                pairs = ids[:n].reshape(-1,2)
                partner[pairs.ravel()] = pairs[:,::-1].ravel()
                if n<len(ids):
                    partner[ids[n:]] = np.roll(ids[n:],1)
        return partner

    def data(self, ep):
        a,b,c=ep
        u,av=np.tile(a.u,2),np.tile(a.v,2)
        cv=np.r_[b.v,c.v]
        cat=self.cat
        tag=cat.tag
        sec=np.log1p(np.maximum(0,cat.seconds[cv]))
        overlap = np.empty(len(cv),bool)
        for begin in range(0,len(cv),10000):
            sl=slice(begin,begin+10000)
            overlap[sl]=np.any(cat.tags[av[sl]]&cat.tags[cv[sl]],axis=1)
        general=[logit(self.q[cv]),logit(self.p[cv]),np.log1p(self.n[cv]),sec,
                 logit(rate(self.profile.user_n[u],self.profile.user_y[u],self.profile.overall,10)),
                 np.log1p(self.profile.user_n[u]),overlap,
                 (cat.author[av]==cat.author[cv])&(cat.author[cv]>0),
                 (cat.music[av]==cat.music[cv])&(cat.music[cv]>0),
                 (cat.length[av]==cat.length[cv])&(cat.length[av]!=0),
                 np.abs(np.log1p(np.maximum(0,cat.seconds[av]))-sec),
                 np.log1p(self.topic_n[tag[av],tag[cv]])]
        general += [cat.length[cv]==k for k in (0,1,2,3,4)]
        p = self.profile
        le,lr = p.lookup(u,cv,"length")
        te,tr = p.lookup(u,cv,"tag")
        ae,ar = p.lookup(u,cv,"author")
        swapped=[p.lookup(self.strangers[u],cv,key)[0] for key in ("length","tag","author")]
        return {
            "global":np.column_stack(general), "length":np.column_stack(general+[le]),
            "identity":np.column_stack(general+[te,ae]),
            "exposure":np.column_stack(general+[le,te,ae]),
            "feedback":np.column_stack(general+[le,te,ae,lr,tr,ar]),
            "stranger":np.column_stack(general+swapped),
            "population":np.column_stack(general+[np.zeros(len(u))]*3),
        }


def study(env,groups,dates,fits=None):
    log = read_events(RANDOM,groups,*dates)
    ep=episodes(env,log)
    a,b,c=ep
    data=env.data(ep)
    if fits is None:
        y=np.r_[b.y,c.y]
        w=np.tile(equal_viewer_weights(a.u),2)
        fits={k:fit_logistic(data[k],y,w) for k in MODELS}
    policies={}
    for k,d in data.items():
        fit=fits["exposure" if k in ("stranger","population") else k]
        sb,sc=np.split(predict(fit,d),2)
        policies[k]=choose(sb,sc)
    n=env.profile.user_n[a.u]
    policies["gate20"]=np.where(n>=20,policies["exposure"],policies["global"])
    return fits,a,b,c,n,policies


def summarize(cohort,a,b,c,n,policies):
    rows=[]
    for mask_name,mask in (("all",np.ones(len(a),bool)),("0_to_4",n<5),
                           ("5_to_19",(n>=5)&(n<20)),("20_or_more",n>=20)):
        if not mask.any():
            continue
        u=a.u[mask]
        for model,base in CONTRASTS:
            diff=policies[model][mask]-policies[base][mask]
            delta=diff*(b.y[mask]-c.y[mask])
            x=average(delta,u)
            family=3*len(CONTRASTS) if mask_name=="all" else 1
            alpha=.025/family
            v,lo,hi=np.array(band(delta,u,family))*1000
            rows.append(dict(cohort=cohort,scope=mask_name,model=model,base=base,
                             users=len(x),episodes=len(u),switches=int((diff!=0).sum()),
                             switches_per_1000=1000*average(diff!=0,u).mean(),
                             gain_per_1000=v,t_lo=lo,t_hi=hi,
                             bounded_lo=-1000*upper_bounded(-x,alpha),
                             bounded_hi=1000*upper_bounded(x,alpha)))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase",choices=("freeze","test"))
    args=parser.parse_args()
    env=Audience()
    if args.phase=="freeze":
        fits,*_=study(env,(4,5),(20220427,20220430))
        FROZEN.write_text(json.dumps(fits,indent=2)+"\n")
        return
    fits=json.loads(FROZEN.read_text())
    results,material,checks=[],[],[]
    for cohort in (2,3):
        _,a,b,c,n,policies=study(env,(cohort,),(20220502,20220508),fits)
        results.extend(summarize(str(cohort),a,b,c,n,policies))
        material.append((a,b,c,n,policies))
        users=np.unique(a.u)
        p=env.profile
        own=rate(p.user_n,p.user_y,p.overall,10)
        other=env.strangers[users]
        checks.append(dict(cohort=cohort,users=len(users),same=int((users==other).sum()),
                           median_count_difference=float(np.median(abs(p.user_n[users]-p.user_n[other]))),
                           mean_abs_count_difference=float(np.mean(abs(p.user_n[users]-p.user_n[other]))),
                           mean_abs_past_rate_difference=float(np.mean(abs(own[users]-own[other])))))
    a,b,c=[np.concatenate([m[i] for m in material]).view(np.recarray) for i in range(3)]
    n=np.r_[material[0][3],material[1][3]]
    policies={k:np.r_[material[0][4][k],material[1][4][k]] for k in material[0][4]}
    results.extend(summarize("pooled",a,b,c,n,policies))
    write_rows("audience-identity.csv",results)
    write_rows("audience-matching.csv",checks)


if __name__=="__main__":
    main()
