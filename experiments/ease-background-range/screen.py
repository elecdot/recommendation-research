"""Evaluate every prespecified rule on screening labels and freeze choices before assessment."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np

from workspace import CACHE,HERE,OUT,REAL,SETTINGS,digest,read,read_json,rules,write_json,write_rows
from candidates import ABS_B,COARSE,RADII,REL_B,directions
from range_rank import components,evaluate
from settings import fold_for,load_model,old_rows


def formula(radii):
    pairs={(r*a,r*c) for r in radii for a,c in directions()}
    if 1 in radii:pairs.add((0.,0.))
    return {(a,c,b) for a,c in pairs for b in set(ABS_B)|{max(abs(a),abs(c))*q for q in REL_B}}


def pick(scored,only=None):
    def choose(degree):
        pool=(r for r in scored if (only is None or r in only) and (not degree or r[2]==0))
        return max(pool,key=lambda r:(scored[r],-abs(r[2]),-abs(r[1]),-abs(r[0])))
    return {k:list(choose(k=="degree")) for k in ("degree","full")}


def coords(row):
    return tuple(float(row[k]) for k in ("a","c","b"))


def stats(scored,pair):
    return {k:float(scored[tuple(v)]) for k,v in pair.items() if k in ("degree","full")}


def evalmap(sc,fold,table,scale,rr,limit=False,native=False):
    v=evaluate(sc,fold,table,scale,rr,limit=limit,native=native)
    return [{rule:float(s) for rule,s in zip(rr,arr[:,0])} for arr in v]


def ties(sc,fold,table,scale,selected,k=100):
    data={key:[] for key in selected}
    for p,e,z,r,y,*_ in components(sc,fold,table,scale):
        for key,(a,c,b) in selected.items():
            g=a*e.astype(float)+c*z.astype(float)+b*r.astype(float)
            for i in range(len(g)):
                ids=np.flatnonzero(y[i]!=-2);v=g[i,ids]
                boundary=np.partition(v,len(v)-k)[-k]
                keep=ids[v>=boundary]
                direct=keep[np.lexsort((keep,-g[i,keep]))[:k]]
                ray=keep[np.lexsort((keep,-p[i,keep],-g[i,keep]))[:k]]
                data[key].append((np.count_nonzero(v==boundary),not np.array_equal(direct,ray),
                                  not np.array_equal(np.sort(direct),np.sort(ray))))
    return {key:{"mean_at_boundary":float(np.mean(v,axis=0)[0]),
                 "median_at_boundary":float(np.median(np.array(v)[:,0])),
                 "users_boundary_tied":int((np.array(v)[:,0]>1).sum()),
                 "changed_top100_order":int(np.sum(v,axis=0)[1]),
                 "changed_top100_members":int(np.sum(v,axis=0)[2])} for key,v in data.items()}


def train(setting):
    dest=OUT/"screen"/setting
    if (dest/"lock.json").exists():
        existing=read_json(dest/"lock.json")
        assert existing["finite_sha256"]==digest(HERE/"candidates.csv")
        assert all(digest(dest/f)==h for f,h in existing["score_digests"].items())
        print(setting,"screen already frozen",flush=True);return
    print(setting,"loading bank and screening cohort",flush=True)
    sc,table,scale=load_model(setting); fold=fold_for(setting,"screen")
    finite=rules("candidates");norm=rules("limit-candidates")
    s,=evalmap(sc,fold,table,scale,finite)
    old=old_rows(setting,"grid")
    old_error=max(abs(s[coords(r)]-float(r.get("ndcg100",r.get("screen_ndcg100")))) for r in old)
    if old_error>2e-6: raise ValueError((setting,"old grid discrepancy",old_error))
    old_winners={r["family"]:list(coords(r)) for r in old_rows(setting,"choices")}
    checks=("degree","full")
    curves={}; values={}
    for R in (5,8,16,32,64,128):
        subset={r for r in finite if max(abs(r[0]),abs(r[1]))<=R}
        curves[str(R)]=pick(s,subset);values[str(R)]=stats(s,curves[str(R)])
    plateau={k:all(values[str(right)][k]-values[str(left)][k]<=.0002 for left,right in ((32,64),(64,128))) for k in checks}
    fixed=pick(s,formula(RADII)|COARSE)
    if setting in REAL or not all(plateau.values()):
        tail=sorted(formula((256,512))); extra,=evalmap(sc,fold,table,scale,tail);s.update(extra)
        for R in (256,512):
            curves[str(R)]=pick(s,{r for r in s if max(abs(r[0]),abs(r[1]))<=R})
            values[str(R)]=stats(s,curves[str(R)])
        tail_plateau={k:all(values[str(b)][k]-values[str(a)][k]<=.0002 for a,b in ((128,256),(256,512))) for k in checks}
    else:tail_plateau=plateau
    zero,ray=evalmap(sc,fold,table,scale,norm,limit=True)
    limits={"zero":pick(zero),"ray":pick(ray)}
    limit_scores={"zero":stats(zero,limits["zero"]),"ray":stats(ray,limits["ray"])}
    tailkey="512" if "512" in curves else "128"
    sets={"finite":curves["128"],"formula":fixed,"tail":curves[tailkey]}
    direct={}
    for label,sel in sets.items():
        a,c,_=sel["degree"]; bg=tuple(sel["degree"][:2])
        admissible=s if label!="formula" else (formula(RADII)|COARSE)
        bs=sorted({r[2] for r in admissible if r[:2]==bg})
        rr=[(a,c*scale,b) for b in bs]
        ds,=evalmap(sc,fold,table,scale,rr,native=True)
        best=max(rr,key=lambda r:(ds[r],-abs(r[2])))
        direct[label]={"b":best[2],"screen_ndcg100":ds[best]}
    selected={f"{n}-{f}":tuple(v) for n,m in limits.items() for f,v in m.items()}
    tstats=ties(sc,fold,table,scale,selected)
    write_rows(dest/"finite.csv", [dict(a=a,c=c,b=b,screen_ndcg100=v) for (a,c,b),v in s.items()])
    write_rows(dest/"limits.csv", [dict(a=a,c=c,b=b,p_zero=zero[a,c,b],ray=ray[a,c,b]) for a,c,b in norm])
    write_json(dest/"lock.json",dict(setting=setting,scale=float(scale),screen_users=len(fold.sample),
               finite_sha256=digest(HERE/"candidates.csv"),limit_sha256=digest(HERE/"limit-candidates.csv"),
               screen_code=implementation(),score_digests={f:digest(dest/f) for f in ("finite.csv","limits.csv")},
               old_rules=len(old),max_old_screen_error=old_error,old=old_winners,sets=sets,direct=direct,
               curves=curves,curve_values=values,plateau=plateau,tail_plateau=tail_plateau,
               limits=limits,limit_scores=limit_scores,ties=tstats))
    print(setting,"screen locked",len(s),old_error,flush=True)


def implementation():
    return {name:digest(HERE/name) for name in ("workspace.py","candidates.py","settings.py","range_rank.py",
                                                "range_rank.cpp","screen.py")}


def seal():
    hashes={}
    for setting in SETTINGS:
        path=OUT/"screen"/setting/"lock.json"; rec=read_json(path)
        assert rec["setting"]==setting and rec["screen_users"]==1024
        assert rec["screen_code"]==implementation()
        assert rec["finite_sha256"]==digest(HERE/"candidates.csv") and rec["limit_sha256"]==digest(HERE/"limit-candidates.csv")
        assert all(digest(path.parent/f)==h for f,h in rec["score_digests"].items())
        hashes[setting]=digest(path)
    write_json(OUT/"screen/manifest.json",{"locks":hashes,"screen_code":implementation()})
    print("All 27 screening decisions locked",digest(OUT/"screen/manifest.json"))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("settings",nargs="*");p.add_argument("--workers",type=int,default=1);p.add_argument("--seal",action="store_true")
    args=p.parse_args()
    if args.seal:seal()
    else:
        jobs=args.settings or SETTINGS
        assert all(t in SETTINGS for t in jobs)
        with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn")) as pool:
            list(pool.map(train,jobs))
