"""Independently replay and archive the entire direct-native beta screening subgrids."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np
from workspace import HERE,OUT,SETTINGS,digest,read,read_json,write_json,write_rows
from candidates import COARSE,RADII
from screen import formula
from settings import load_model,fold_for


def audit(setting):
    path=OUT/"screen"/setting
    lock=read_json(path/"lock.json")
    check=path/"direct-check.json"
    if check.exists():
        old=read_json(check)
        assert old["screen_lock"]==digest(path/"lock.json") and old["code"]==digest(HERE/"direct_audit.py")
        assert old["scores_sha256"]==digest(path/"direct-beta.csv")
        assert old["comparison_sha256"]==digest(path/"direct-vs-full.csv")
        return
    sc,table,scale=load_model(setting);fold=fold_for(setting,"screen")
    finite=[tuple(float(r[k]) for k in ("a","c","b")) for r in read(path/"finite.csv")]
    selected={};transfer={}
    for label,s in lock["sets"].items():
        a,c,_=s["degree"]
        pool=formula(RADII)|COARSE if label=="formula" else finite
        selected[label]=[(a,c*scale,b) for b in sorted({b for x,z,b in pool if (x,z)==(a,c)})]
        transfer[label]=(a,c*scale,s["full"][2])
    rules=list(dict.fromkeys([r for s in selected.values() for r in s]+list(transfer.values())))
    # The old scorer ranks the full catalog using its independent nth-element kernel.
    score=dict(zip(rules,sc.evaluate(fold,table,1.,rules,[100],degree_centered=True).mean(0)[:,0]))
    out=[];comparison=[]
    finite_scores={tuple(float(r[k]) for k in ("a","c","b")):float(r["screen_ndcg100"])
                   for r in read(path/"finite.csv")}
    for label,rr in selected.items():
        winner=max(rr,key=lambda r:(score[r],-abs(r[2])))
        stored=lock["direct"][label]; original=(winner[0],winner[1],stored["b"])
        assert abs(score[original]-stored["screen_ndcg100"])<2e-6
        assert score[winner]-score[original]<2e-6
        for a,g,b in dict.fromkeys([*rr,transfer[label]]):
            out.append(dict(setting=setting,analysis=label,a=a,native_gamma=g,b=b,screen_ndcg100=score[a,g,b],
                       in_direct_grid=(a,g,b) in rr,transferred_full_beta=(a,g,b)==transfer[label],
                       frozen_winner=b==stored["b"],independent_argmax=b==winner[2]))
        d,ff=lock["sets"][label]["degree"],tuple(lock["sets"][label]["full"])
        b=stored["b"];orig_point=(d[0]+b,d[1]-b/scale,b)
        pool=(formula(RADII)|COARSE) if label=="formula" else {
            r for r in finite if label=="tail" or max(abs(r[0]),abs(r[1]))<=128}
        direct_score=stored["screen_ndcg100"];full_score=finite_scores[ff]
        zero_delta=score[original]-score[d[0],d[1]*scale,0]
        transfer_delta=score[original]-score[transfer[label]]
        comparison.append(dict(analysis=label,direct_beta=b,transferred_beta=ff[2],
              strict_over_zero=zero_delta>0,tied_with_zero=zero_delta==0,
              direct_minus_zero=zero_delta,direct_minus_transferred=transfer_delta,
              within_replay_tolerance_of_zero=abs(zero_delta)<=2e-6,
              direct_screen_ndcg100=direct_score,legacy_full_screen_ndcg100=full_score,
              direct_minus_full=direct_score-full_score,within_replay_tolerance_of_full=abs(direct_score-full_score)<=2e-6,
              raw_strict_over_full=direct_score>full_score,tied_with_full=direct_score==full_score,
              two_rule_nominee="direct" if direct_score>full_score+2e-6 else "legacy_full",
              equivalent_legacy_a=orig_point[0],equivalent_legacy_c=orig_point[1],equivalent_legacy_b=b,
              equivalent_in_finite_grid=orig_point in pool,direct_at_abs_b_boundary=abs(b)==max(abs(r[2]) for r in rr)))
    write_rows(path/"direct-beta.csv",out)
    write_rows(path/"direct-vs-full.csv",comparison)
    write_json(check,dict(setting=setting,screen_lock=digest(path/"lock.json"),code=digest(HERE/"direct_audit.py"),
               scores_sha256=digest(path/"direct-beta.csv"),comparison_sha256=digest(path/"direct-vs-full.csv")))
    print(setting,"direct beta audit",len(out),flush=True)


def main(workers):
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("spawn")) as pool:
        list(pool.map(audit,SETTINGS))
    write_json(OUT/"screen/direct-manifest.json",dict(code=digest(HERE/"direct_audit.py"),
               files={s:{f:digest(OUT/"screen"/s/f) for f in ("direct-beta.csv","direct-vs-full.csv")} for s in SETTINGS}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--workers",type=int,default=1)
    main(p.parse_args().workers)
