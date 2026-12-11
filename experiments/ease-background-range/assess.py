"""Assess locked rules with the historical scorer; all new screening outcomes must be sealed."""
import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
from scipy.stats import beta, t

from workspace import CACHE,CUTS,HERE,OLD,OLD_CACHE,OUT,REAL,ROOT,SETTINGS,digest,read,read_json,write_json,write_rows
from range_rank import evaluate
from screen import implementation,ties
from score_scale import measure_scale
from settings import fold_for,load_model,old_folder,old_rows
from pure_null import popularity_ndcg


def checked(setting):
    manifest=OUT/"screen/manifest.json"
    archived=subprocess.check_output(["git","show",f"HEAD:{manifest.relative_to(ROOT)}"],cwd=ROOT)
    assert archived==manifest.read_bytes(), "Commit the 27 screening locks before assessment"
    direct=OUT/"screen/direct-manifest.json"
    assert subprocess.check_output(["git","show",f"HEAD:{direct.relative_to(ROOT)}"],cwd=ROOT)==direct.read_bytes()
    assert read_json(direct)["code"]==digest(HERE/"direct_audit.py")
    assert all(digest(OUT/"screen"/setting/f)==h for f,h in read_json(direct)["files"][setting].items())
    ray=OUT/"screen/ray-manifest.json"
    assert subprocess.check_output(["git","show",f"HEAD:{ray.relative_to(ROOT)}"],cwd=ROOT)==ray.read_bytes()
    assert read_json(ray)["code"]==digest(HERE/"limit_gate.py")
    assert read_json(ray)["files"][setting]==digest(OUT/"screen"/setting/"ray-gate.json")
    path=OUT/"screen"/setting/"lock.json";m=read_json(manifest)
    assert set(m["locks"])==set(SETTINGS) and digest(path)==m["locks"][setting]
    lock=read_json(path)
    assert lock["screen_code"]==implementation()
    return lock


def interval(values):
    n=len(values);mean=float(np.mean(values));w=t.isf(.025,n-1)*np.std(values,ddof=1)/np.sqrt(n)
    return mean,float(mean-w),float(mean+w)


def assessment_implementation():
    return {f:digest(HERE/f) for f in ("assess.py","score_scale.py","range_rank.py","range_rank.cpp")}


def measure(setting):
    lock=checked(setting)
    signature=assessment_implementation()
    result=OUT/"assessment"/setting
    outfile=result/"effects.csv"
    if (result/"check.json").exists():
        v=read_json(result/"check.json")
        assert v["screen_lock"]==digest(OUT/"screen"/setting/"lock.json") and digest(outfile)==v["effect_sha256"]
        assert v["assessment_code"]==signature and digest(CACHE/setting/"assessment-events.npz")==v["event_sha256"]
        print(setting,"assessment already verified",flush=True)
        return
    sc,table,scale=load_model(setting)
    scale_rows=measure_scale(sc,fold_for(setting,"screen").h,table,scale,lock)
    write_rows(result/"score-scale.csv",scale_rows)
    fold=fold_for(setting,"assessment")
    assert len(fold.sample)==1418 and scale==lock["scale"]
    native={};legacy={};requests={}
    def n(d,b):
        a,c,_=d
        r=(a,c*scale,b);native[r]=None;return ("n",r)
    def f(r):
        r=tuple(r);legacy[r]=None;return ("f",r)
    def add(name,x,y):requests[name]=(x,y)
    oldd=lock["old"]["degree_null"];oldf=lock["old"]["plus_observed_residual"]
    contenders={r["analysis"]:r["two_rule_nominee"] for r in read(OUT/"screen"/setting/"direct-vs-full.csv")}
    probe=read_json(OUT/"screen"/setting/"ray-gate.json")["selected"]
    new=lock["sets"]["finite"];nd=new["degree"];nf=new["full"]
    add("old_native",n(oldd,0),n(oldd,oldf[2]))
    add("old_models",f(oldd),f(oldf))
    add("old_background_new_beta",n(oldd,0),n(oldd,nf[2]))
    add("new_background_old_beta",n(nd,0),n(nd,oldf[2]))
    add("finite_fixed_1.75",n(nd,0),n(nd,1.75))
    add("new_degree_minus_old_degree",n(oldd,0),n(nd,0))
    add("new_full_minus_old_full",f(oldf),f(nf))
    cap5=lock["curves"]["5"]
    add("cap5_degree_minus_old_degree",n(oldd,0),n(cap5["degree"],0))
    add("finite_degree_minus_cap5_degree",n(cap5["degree"],0),n(nd,0))
    add("cap5_full_minus_old_full",f(oldf),f(cap5["full"]))
    add("finite_full_minus_cap5_full",f(cap5["full"]),f(nf))
    for tag,selected in list(lock["sets"].items())+[("ray_probe",probe)]+[(f"cap_{s}",r) for s,r in lock["curves"].items()]:
        d,ff=selected["degree"],selected["full"]
        add(tag+"_native",n(d,0),n(d,ff[2]))
        add(tag+"_models",f(d),f(ff))
        if tag in lock["direct"]:
            add(tag+"_direct",n(d,0),n(d,lock["direct"][tag]["b"]))
            nominee=n(d,lock["direct"][tag]["b"]) if contenders[tag]=="direct" else f(ff)
            add(tag+"_screen_nominated_minus_degree",n(d,0),nominee)
    def eval_old(rr,s,native_mode,kind):
        v=sc.evaluate(fold,table,s,rr,CUTS,degree_centered=native_mode)
        return {(kind,r):v[:,i] for i,r in enumerate(rr)}
    events=eval_old(list(native),1.,True,"n")|eval_old(list(legacy),scale,False,"f")
    scaled={}
    for tag,fs in lock["sets"].items():
        a,c,_=fs["degree"];b=fs["full"][2]
        off=("scaled",(a,c,0));on=("scaled",(a,c,b))
        scaled[off[1]]=None;scaled[on[1]]=None
        add(tag+"_fitted_scale",off,on)
    events|=eval_old(list(scaled),scale,True,"scaled")
    limits=lock["limits"]
    lims=list(dict.fromkeys(tuple(r) for fs in limits.values() for r in fs.values()))
    z,ray=evaluate(sc,fold,table,scale,lims,limit=True,ks=CUTS,user=True)
    for name,ev in (("zero",z),("ray",ray)):
        for i,r in enumerate(lims): events[name,r]=ev[:,i]
        dd,ff=[(name,tuple(limits[name][k])) for k in ("degree","full")]
        add("limit_"+name+"_models",dd,ff)
        add("limit_"+name+"_degree_minus_finite",n(nd,0),dd)
        add("limit_"+name+"_full_minus_finite",f(nf),ff)
    for fs in ("degree","full"):
        # The direction chosen for dropping p; compare only the tie policy at that direction.
        rr=tuple(limits["zero"][fs])
        add("ray_tie_minus_zero_"+fs,("zero",rr),("ray",rr))
    if setting not in REAL:
        with np.load(OLD_CACHE/"pure-null-128"/setting/"events.npz") as prev:
            train_pop=prev["popularity_minus_degree"][1]
        # This privileged diagnostic is assessed only after the 27 locks. Its scores
        # do not enter any learned rule and must match the previously published means.
        supplied=popularity_ndcg((fold.h+fold.y).getnnz(axis=0),fold)
        reference=[r for r in read(OLD/"results/pure-null/given-cohort-frequency.csv")
                   if int(r["world"])==int(setting[-3:])]
        np.testing.assert_allclose(supplied.mean(0),[float(r["given_cohort_frequency"]) for r in reference],atol=1e-12,rtol=0)
        events["benchmark","training"]=train_pop;events["benchmark","privileged"]=supplied
        add("training_frequency_minus_new_degree",n(nd,0),("benchmark","training"))
        add("privileged_frequency_minus_new_degree",n(nd,0),("benchmark","privileged"))
        add("privileged_frequency_minus_old_degree",n(oldd,0),("benchmark","privileged"))
    computed={};rows=[]
    for name,(lf,rt) in requests.items():
        off,on=events[lf],events[rt];computed[name]=np.stack([off,on])
        for j,k in enumerate(CUTS):
            diff,lo,hi=interval(on[:,j]-off[:,j])
            rows.append(dict(setting=setting,contrast=name,k=k,users=len(fold.sample),
                             off=float(off[:,j].mean()),on=float(on[:,j].mean()),diff=diff,lo=lo,hi=hi))
    if setting==REAL[0]:
        prior={int(r["k"]):float(r["diff"]) for r in read(OLD/"results/degree-centered-fixed.csv")
               if r["reference"]=="native_magnitude" and r["background_anchor"]=="degree_null"}
    else:
        prior={int(r["k"]):float(r["diff"]) for r in old_rows(setting,"effects") if r["contrast"]=="native_selected"}
    old_actual={r["k"]:r["diff"] for r in rows if r["contrast"]=="old_native"}
    drift=max(abs(old_actual[k]-prior[k]) for k in CUTS)
    assert drift<2e-6, (setting,drift)
    replay=[]
    def compare_events(name,original):
        repeat=computed[name]
        assert repeat.shape==original.shape==(2,1418,3)
        for label,v,w in (("off",repeat[0],original[0]),("on",repeat[1],original[1]),
                          ("on_minus_off",repeat[1]-repeat[0],original[1]-original[0])):
            for j,k in enumerate(CUTS):
                delta=v[:,j]-w[:,j]
                replay.append(dict(setting=setting,contrast=name,quantity=label,k=k,users=len(delta),
                     max_abs_user_error=float(np.max(abs(delta))),mean_signed_error=float(delta.mean()),
                     mean_abs_user_error=float(np.mean(abs(delta))),nonidentical_values=int(np.count_nonzero(delta)),
                     users_above_1e_12=int(np.count_nonzero(abs(delta)>1e-12))))
                assert abs(delta.mean())<2e-6
    if setting not in REAL:
        with np.load(OLD_CACHE/"pure-null-128"/setting/"events.npz") as previous:
            compare_events("old_native",previous["native_selected"])
            compare_events("old_models",previous["selected_full_minus_degree"])
    elif setting==REAL[0]:
        with np.load(OLD_CACHE/"check-users.npz") as previous:
            np.testing.assert_array_equal(previous["validation_positions"],fold.sample)
            np.testing.assert_array_equal(previous["cutoffs"],CUTS)
            compare_events("old_models",previous["ndcg"][:,:2].transpose(1,0,2))
    if replay:write_rows(result/"old-event-replay.csv",replay)
    basis_gap=max(float(np.max(abs(events[n(s["degree"],0)].mean(0)-events[f(s["degree"])].mean(0)))) for s in lock["sets"].values())
    assert basis_gap<2e-5, (setting,basis_gap)
    root=CACHE/setting;root.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(root/"assessment-events.npz",**computed)
    tt=ties(sc,fold,table,scale,{f"{name}-{fam}":tuple(r) for name,fs in limits.items() for fam,r in fs.items()})
    write_rows(outfile,rows)
    assert assessment_implementation()==signature
    write_json(result/"check.json",dict(setting=setting,screen_lock=digest(OUT/"screen"/setting/"lock.json"),
               assessment_code=signature,
               event_sha256=digest(root/"assessment-events.npz"),effect_sha256=digest(outfile),
               max_old_gain_error=drift,max_mean_degree_coordinate_error=basis_gap,ties=tt))
    print(setting,"assessment archived",flush=True)


def cp(k,n,alpha):
    return (float(beta.ppf(alpha,k,n-k+1)) if k else 0.,
            float(beta.ppf(1-alpha,k+1,n-k)) if k<n else 1.)


def summarize():
    locks={s:checked(s) for s in SETTINGS};all_rows=[];checks=[];curves=[];selected=[];tie_rows=[];scale_rows=[];replications=[]
    for s,lock in locks.items():
        out=OUT/"assessment"/s
        scale_rows.extend(read(out/"score-scale.csv"))
        if (out/"old-event-replay.csv").is_file():replications.extend(read(out/"old-event-replay.csv"))
        record=read_json(out/"check.json");assert record["event_sha256"]==digest(CACHE/s/"assessment-events.npz")
        assert record["assessment_code"]==assessment_implementation()
        rows=read(out/"effects.csv")
        with np.load(CACHE/s/"assessment-events.npz") as raw:
            for r in rows:
                off,on=raw[r["contrast"]][:,:,CUTS.index(int(r["k"]))]
                np.testing.assert_allclose([off.mean(),on.mean(),*interval(on-off)],
                    [float(r[c]) for c in ("off","on","diff","lo","hi")],atol=1e-13,rtol=0)
        all_rows.extend(rows)
        checks.append(dict(setting=s,scale=lock["scale"],old_screen_rules=lock["old_rules"],
              max_old_screen_error=lock["max_old_screen_error"],max_old_gain_error=record["max_old_gain_error"],
              max_mean_degree_coordinate_error=record["max_mean_degree_coordinate_error"]))
        for cap,fs in lock["curves"].items():
            for fam,rr in fs.items():
                a,c,b=rr;rulesize=max(abs(a),abs(c))
                curves.append(dict(setting=s,cap=cap,family=fam,a=a,c=c,b=b,winner_radius=rulesize,
                    at_radius_cap=rulesize==int(cap),screen_ndcg100=lock["curve_values"][cap][fam]))
        for tag,fs in lock["sets"].items():
            for fam,rr in fs.items():
                selected.append(dict(setting=s,analysis=tag,family=fam,a=rr[0],c=rr[1],b=rr[2],scale=lock["scale"]))
        for tag,fs in lock["limits"].items():
            for fam,rr in fs.items():
                selected.append(dict(setting=s,analysis="limit_"+tag,family=fam,a=rr[0],c=rr[1],b=rr[2],scale=lock["scale"]))
        for phase,d in (("screen",lock["ties"]),("assessment",record["ties"])):
            for key,v in d.items():tie_rows.append(dict(setting=s,phase=phase,choice=key,**v))
    write_rows(OUT/"effects.csv",all_rows);write_rows(OUT/"reconstruction.csv",checks)
    write_rows(OUT/"choices.csv",selected);write_rows(OUT/"curves.csv",curves);write_rows(OUT/"ties.csv",tie_rows)
    write_rows(OUT/"score-scale.csv",scale_rows)
    write_rows(OUT/"old-event-replay.csv",replications)
    by={(r["setting"],r["contrast"],int(r["k"])):r for r in all_rows}
    metric=lambda s,c:float(by[s,c,100]["diff"])
    overall=[];rates=[];ws=SETTINGS[3:];n=len(ws)
    for c in sorted({r["contrast"] for r in all_rows}):
        if not all((s,c,100) in by for s in ws):continue
        vals=np.array([metric(s,c) for s in ws]);m,lo,hi=interval(vals)
        overall.append(dict(contrast=c,worlds=n,mean=m,mean_lo=lo,mean_hi=hi,
                        median=np.median(vals),minimum=vals.min(),maximum=vals.max(),positive=int(sum(vals>0)),
                        zero=int(sum(vals==0)),above_002=int(sum(vals>=.002))))
    modes=[(label,label+"_native") for label in ("finite","formula","tail","ray_probe","old")]
    modes += [(label+"_direct",label+"_direct") for label in ("finite","formula","tail")]
    for label,name in modes:
        v=np.array([metric(s,name) for s in ws])
        anchors={s:metric(s,name) for s in REAL}|{"historical_fixed":.004585745194059803,
                 "historical_A":.003570315701040706,"historical_B":.004659859158362186,"practical":.002}
        for target,threshold in anchors.items():
            hits=v>=threshold; hit=int(hits.sum())
            key="tail_plateau" if label.startswith("tail") or label=="ray_probe" else "plateau"
            u=sum(not h and not all(locks[s][key].values()) for s,h in zip(ws,hits))
            uu=sum(not h and (not all(locks[s][key].values()) or any(
                read_json(OUT/"screen"/s/"ray-gate.json")["triggered"].values())) for s,h in zip(ws,hits))
            lo,hi=cp(hit,n,.025);one=cp(hit,n,.05)[1];worst=cp(hit+u,n,.05)[1]
            rates.append(dict(analysis=label,threshold_source=target,threshold=threshold,worlds=n,hits=hit,rate=hit/n,
                       exact95_lo=lo,exact95_hi=hi,upper_one95=one,unclosed_nonhits=u,stress_hits=hit+u,stress_upper_one95=worst,
                       unclosed_including_ray=uu,stress_hits_with_ray=hit+uu,stress_upper_with_ray=cp(hit+uu,n,.05)[1]))
    write_rows(OUT/"world-summary.csv",overall);write_rows(OUT/"recurrence.csv",rates)
    write_rows(OUT/"world-changes.csv",[dict(world=s,old=metric(s,"old_native"),expanded=metric(s,"finite_native"),
                change=metric(s,"finite_native")-metric(s,"old_native"),formula=metric(s,"formula_native"),
                tail=metric(s,"tail_native"),plateau=all(locks[s]["plateau"].values()),
                tail_plateau=all(locks[s]["tail_plateau"].values())) for s in ws])
    print("Wrote registered comparisons for all 27 settings.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("settings",nargs="*")
    p.add_argument("--workers",type=int,default=1);p.add_argument("--summarize",action="store_true");args=p.parse_args()
    if args.summarize:summarize()
    else:
        jobs=args.settings or SETTINGS
        assert all(s in SETTINGS for s in jobs)
        with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("spawn")) as pool:
            list(pool.map(measure,jobs))
