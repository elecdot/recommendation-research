"""Derive the registered decision table and a descriptive plot without selecting any models."""
import argparse
from pathlib import Path
import platform
import json
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.stats import t
from workspace import CACHE,DATA,HERE,OLD,OLD_CACHE,OUT,REAL,ROOT,SETTINGS,digest,read,read_json,write_json,write_rows
from pure_null import INPUTS,MASTER
from chain_stability import CHAINS,EXTRA
from nulls import SEEDS
from candidates import COARSE,RADII
from screen import formula


def tables():
    data_hashes={f:digest(DATA/f) for f in INPUTS};assert data_hashes==INPUTS
    real_empirical=digest(DATA/"selected-ridge-256-p01.npz")
    assert real_empirical=="39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b"
    refs=[]
    for bank,ids,directory in zip(REAL,(SEEDS,CHAINS,EXTRA),("", "matched-yelp","matched-yelp-second")):
        graphs=[]
        for seed in ids:
            path=OLD_CACHE/f"null-{seed}.npz" if not directory else OLD_CACHE/"chain-length"/f"{seed}-128.npz"
            graph=""
            if directory:
                with np.load(path) as f:graph=json.loads(str(f["metadata"]))["graph_sha256"]
                graphs.append(graph)
            refs.append(dict(setting=bank,seed=seed,attempts_per_user=SEEDS[seed] if not directory else 128,
                             file=path.name,file_sha256=digest(path),archived_graph_sha256=graph))
        if directory:assert graphs==read_json(OLD/"results"/directory/"run.json")["reference_graphs"]
    write_rows(OUT/"real-reference-inputs.csv",refs)
    write_json(OUT/"run.json",dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                uv_lock_sha256=digest(ROOT/"uv.lock"),inputs_sha256=data_hashes,world_master_seed=MASTER,
                world_ids=list(range(1,25)),reference_length=128,synthetic_references=4,ridge=256,
                real_empirical_bank_sha256=real_empirical,global_catalog_fraction=.01,screen_users=1024,assessment_users=1418,cutoffs=[20,100,500],
                finite_sha256=digest(HERE/"candidates.csv"),limit_sha256=digest(HERE/"limit-candidates.csv"),
                screen_manifest=digest(OUT/"screen/manifest.json"),direct_manifest=digest(OUT/"screen/direct-manifest.json"),
                ray_manifest=digest(OUT/"screen/ray-manifest.json"),
                code_sha256={p.name:digest(p) for p in sorted(HERE.glob("*.py"))}|{"range_rank.cpp":digest(HERE/"range_rank.cpp")}))
    effects={(r["setting"],r["contrast"]):r for r in read(OUT/"effects.csv") if r["k"]=="100"}
    rates={(r["analysis"],r["threshold_source"]):r for r in read(OUT/"recurrence.csv")}
    decisions=[]
    for variant in ("finite","formula","tail"):
        for s in REAL:
            x=effects[s,variant+"_native"];r=rates[variant,s]
            decision=(float(x["diff"])>=.002 and float(x["lo"])>0 and float(r["upper_one95"])<.2)
            decisions.append(dict(analysis=variant,reference=s,old_native=effects[s,"old_native"]["diff"],
                 new_native=x["diff"],user_lo=x["lo"],user_hi=x["hi"],models=effects[s,variant+"_models"]["diff"],
                 direct=effects[s,variant+"_direct"]["diff"],world_hits=r["hits"],upper_one95=r["upper_one95"],
                 stress_hits=r["stress_hits"],stress_upper_one95=r["stress_upper_one95"],numeric_criterion=decision))
    write_rows(OUT/"decision.csv",decisions)
    independent=[]
    for mode in ("finite","formula","tail"):
        for s in REAL:
            k=mode+"_direct";x=effects[s,k];r=rates[k,s]
            independent.append(dict(analysis=mode,reference=s,native_direct=x["diff"],user_lo=x["lo"],user_hi=x["hi"],
                   world_hits=r["hits"],upper_one95=r["upper_one95"],stress_hits=r["stress_hits"],
                   stress_upper_one95=r["stress_upper_one95"],numeric_criterion=float(x["diff"])>=.002
                   and float(x["lo"])>0 and float(r["upper_one95"])<.2))
    write_rows(OUT/"direct-decision.csv",independent)
    write_rows(OUT/"direct-screen-comparison.csv",[dict(setting=s,**r) for s in SETTINGS
                                                   for r in read(OUT/"screen"/s/"direct-vs-full.csv")])
    relative=[]
    for mode in ("old","finite","formula","tail"):
        key=mode+"_native"
        rel=lambda s:float(effects[s,key]["diff"])/float(effects[s,key]["off"])
        vals=np.array([rel(s) for s in SETTINGS[3:]])
        for s in REAL:
            relative.append(dict(analysis=mode,reference=s,real_relative=rel(s),world_mean=vals.mean(),
                       world_median=np.median(vals),world_max=vals.max(),at_least_real=int((vals>=rel(s)).sum())))
    write_rows(OUT/"relative-descriptive.csv",relative)
    changes=[]
    for s in SETTINGS:
        with np.load(CACHE/s/"assessment-events.npz") as events:
            for old,new in (("old_native","finite_native"),("old_models","finite_models")):
                before,after=events[old],events[new]
                diff=(after[1]-after[0])-(before[1]-before[0])
                for j,k in enumerate((20,100,500)):
                    v=diff[:,j];m=float(v.mean());w=t.isf(.025,len(v)-1)*v.std(ddof=1)/np.sqrt(len(v))
                    changes.append(dict(setting=s,old=old,new=new,k=k,change=m,user_lo=m-w,user_hi=m+w))
    write_rows(OUT/"paired-change.csv",changes)
    path_rows=[];limit_readout=[]
    for pop,settings in [(s,(s,)) for s in REAL]+[("24 null worlds",SETTINGS[3:])]:
        series={}
        for s in settings:
            with np.load(CACHE/s/"assessment-events.npz") as events:
                series[s]=[events[key][0,:,1] for key in ("old_native","cap_5_native","finite_native","tail_native")]
        stages=("old","cap5","cap128","tail")
        for i,stage in enumerate(stages):
            val=float(np.mean([series[s][i].mean() for s in settings]))
            m=lo=hi=""
            if i:
                samples=[series[s][i]-series[s][i-1] for s in settings]
                v=samples[0] if len(settings)==1 else np.array([delta.mean() for delta in samples])
                m=float(v.mean());w=t.isf(.025,len(v)-1)*v.std(ddof=1)/np.sqrt(len(v));lo=m-w;hi=m+w
            path_rows.append(dict(population=pop,stage=stage,assessment_ndcg100=val,previous=stages[i-1] if i else "",
                      paired_change=m,change_lo=lo,change_hi=hi,interval_unit="users" if len(settings)==1 else "worlds",
                      interval_n=1418 if len(settings)==1 else len(settings)))
        for model in ("finite_models","limit_zero_models","limit_ray_models"):
            limit_readout.append(dict(population=pop,model=model,
                        degree_score=np.mean([float(effects[s,model]["off"]) for s in settings]),
                        full_score=np.mean([float(effects[s,model]["on"]) for s in settings]),
                        full_minus_degree=np.mean([float(effects[s,model]["diff"]) for s in settings])))
    write_rows(OUT/"degree-path.csv",path_rows);write_rows(OUT/"limit-readout.csv",limit_readout)
    cs=read(OUT/"curves.csv")
    f={(r["setting"],int(r["cap"]),r["family"]):r for r in cs}
    ws=SETTINGS[3:];rows=[]
    for cap in (5,8,16,32,64,128):
        for fam in ("degree","full"):
            v=np.array([float(f[s,cap,fam]["screen_ndcg100"])-float(f[s,5,fam]["screen_ndcg100"]) for s in ws])
            rows.append(dict(cap=cap,family=fam,worlds=len(ws),mean_gain_over_cap5=v.mean(),q25=np.quantile(v,.25),
                      median=np.median(v),q75=np.quantile(v,.75),at_radius_cap=sum(f[s,cap,fam]["at_radius_cap"]=="True" for s in ws)))
    write_rows(OUT/"radius-summary.csv",rows)
    fits=[]
    for s in SETTINGS[3:]:
        lock=read_json(CACHE/s/"bank-lock.json")
        for f in lock["fits"]:
            item="bank.npz" if f["fit"]==0 else f"ref-{f['fit']}.npz"
            fits.append(dict(world=f["world"],fit=f["fit"],start_seed=f["start_seed"],chain_seed=f["chain_seed"],
                      graph_sha256=f["graph_sha256"],cutoff=f["cutoff"],retained=f["retained"],negative=f["negative"],
                      fit_file=item,fit_file_sha256=f["files"][item],original_code_sha256=lock["source"]))
    assert len(fits)==120 and len({r["graph_sha256"] for r in fits})==120
    write_rows(OUT/"reconstructed-fits.csv",fits)
    edge=[];limrows=[]
    for s in SETTINGS:
        lock=read_json(OUT/"screen"/s/"lock.json")
        tail="512" if "512" in lock["curves"] else "128"
        for fam in ("degree","full"):
            central=lock["curve_values"]["128"][fam];last=lock["curve_values"][tail][fam]
            zero=lock["limit_scores"]["zero"][fam];ray=lock["limit_scores"]["ray"][fam]
            limrows.append(dict(setting=s,family=fam,finite_128=central,tail_cap=tail,finite_tail=last,
                        hard_zero=zero,exact_ray=ray,zero_minus_128=zero-central,ray_minus_128=ray-central,
                        ray_minus_tail=ray-last,ray_above_tail_by_0002=ray-last>.0002))
        all_rules={tuple(float(r[x]) for x in ("a","c","b")) for r in read(OUT/"screen"/s/"finite.csv")}
        for mode,fs in lock["sets"].items():
            a,c,b=fs["full"]
            eligible=(formula(RADII)|COARSE) if mode=="formula" else all_rules
            bound=max(abs(y) for x,z,y in eligible if (x,z)==(a,c))
            edge.append(dict(setting=s,analysis=mode,a=a,c=c,b=b,background_radius=max(abs(a),abs(c)),
                             max_abs_b_at_background=bound,full_at_abs_b_boundary=abs(b)==bound))
    write_rows(OUT/"beta-boundaries.csv",edge)
    write_rows(OUT/"limit-frontier.csv",limrows)
    primary_tests={mode:all(d["numeric_criterion"] for d in decisions if d["analysis"]==mode)
                   for mode in ("finite","formula","tail")}
    direct_tests={mode:all(d["numeric_criterion"] for d in independent if d["analysis"]==mode)
                  for mode in ("finite","formula","tail")}
    probe_tests={s:(float(effects[s,"ray_probe_native"]["diff"])>=.002 and
                   float(effects[s,"ray_probe_native"]["lo"])>0 and
                   float(rates["ray_probe",s]["upper_one95"])<.2) for s in REAL}
    late={s:read_json(OUT/"screen"/s/"lock.json") for s in SETTINGS}
    remaining_real=[s for s in REAL if not all(late[s]["tail_plateau"].values())]
    remaining_world=[s for s in SETTINGS[3:] if not all(late[s]["tail_plateau"].values())]
    first_stress=max(float(rates["finite",s]["stress_upper_with_ray"]) for s in REAL)
    final_stress=max(float(rates["tail",s]["stress_upper_with_ray"]) for s in REAL)
    ready=(all(primary_tests.values()) and all(direct_tests.values()) and all(probe_tests.values())
           and not remaining_real and len(remaining_world)<=4 and final_stress<.2)
    write_json(OUT/"branch.json",dict(
        working_branch="advance_to_independent_review" if ready else "investigate_before_prospective_assessment",
        eligible_for_review_of_next_phase=ready,assessments_are_development_replays=True,
        recurrence_interval_scope="operational, reused world draws and past settings; not prospective",
        real_banks=list(REAL),magnitude_threshold=.002,world_frequency_boundary=.2,
        primary_numeric_pass_all_three_banks=primary_tests,direct_numeric_pass_all_three_banks=direct_tests,
        ray_probe_numeric_pass_by_bank=probe_tests,largest_128_stress_upper_with_ray=first_stress,
        largest_tail_stress_upper_with_ray=final_stress,post_tail_unclosed_real=remaining_real,
        post_tail_unclosed_worlds=remaining_world,
        endpoint_beta_hits=sum(r["full_at_abs_b_boundary"] for r in edge if r["setting"] in SETTINGS[3:] and r["analysis"]=="finite"),
        screening_manifest_sha256=digest(OUT/"screen/manifest.json"),direct_manifest_sha256=digest(OUT/"screen/direct-manifest.json"),
        ray_manifest_sha256=digest(OUT/"screen/ray-manifest.json")))


def figure():
    e={(r["setting"],r["contrast"]):r for r in read(OUT/"effects.csv") if r["k"]=="100"}
    radius=read(OUT/"radius-summary.csv")
    body=r"""\documentclass[border=7pt]{standalone}
\usepackage{fontspec,xeCJK,pgfplots}
\setmainfont{TeX Gyre Heros}\setCJKmainfont{Noto Sans CJK SC}\pgfplotsset{compat=1.18}
\definecolor{deg}{HTML}{166F75}\definecolor{full}{HTML}{805075}
\begin{document}\begin{tikzpicture}
\begin{axis}[width=6.9cm,height=5cm,xmin=.6,xmax=6.4,xtick={1,2,3,4,5,6},
xticklabels={5,8,16,32,64,128},xlabel={有限候选的背景半径},ylabel={筛选增量（$\times10^{-3}$）},
title={24 个世界：相对半径 5 的筛选变化},ymajorgrids,grid style={gray!20},
scaled y ticks=false,legend style={draw=none,font=\small},legend pos=south east]"""
    for fam,col,label in (("degree","deg","度数"),("full","full","完整")):
        rr=[r for r in radius if r["family"]==fam]
        body+="\n"+r"\addplot["+col+",thick,mark=*] coordinates {"+' '.join(f"({i},{1000*float(r['median']):.8f})" for i,r in enumerate(rr,1))+"};\n"
        body+=r"\addlegendentry{"+label+"（中位数）}\n"
    body+=r"""\end{axis}
\begin{axis}[at={(7.7cm,0)},anchor=south west,width=7.4cm,height=5cm,
ytick={0,1,2,3},yticklabels={零世界,Yelp B,Yelp A,Yelp 先导},ymin=-.55,ymax=3.6,
title={历史与扩展的固定背景开关},xlabel={$\Delta$NDCG@100（$\times10^{-3}$）},
scaled x ticks=false,xmajorgrids,grid style={gray!20},legend style={draw=none,font=\small},
legend pos=south east]"""
    for contrast,col,offset,legend in (("old_native","gray",-.09,"历史"),("finite_native","deg",.09,"扩展")):
        for y,s in enumerate((None,REAL[2],REAL[1],REAL[0])):
            if s:
                d=e[s,contrast];m,lo,hi=[float(d[k])*1000 for k in ("diff","lo","hi")]
            else:
                vals=[float(e[s,contrast]["diff"])*1000 for s in SETTINGS[3:]]
                m,lo,hi=np.median(vals),min(vals),max(vals)
            yy=y+offset
            body+=f"\n\\addplot[{col},thick,forget plot] coordinates {{({lo:.8f},{yy}) ({hi:.8f},{yy})}};\n"
            body+=f"\\addplot[{col},only marks,mark=*,forget plot] coordinates {{({m:.8f},{yy})}};\n"
        body+=f"\\addlegendimage{{{col},thick,mark=*}}\\addlegendentry{{{legend}}}\n"
    body+=r"\end{axis}\end{tikzpicture}\end{document}"
    with TemporaryDirectory(prefix="ease-range-plot-") as temp:
        path=Path(temp)
        (path/"range.tex").write_text(body)
        subprocess.run(["xelatex","-interaction=batchmode","-halt-on-error","range.tex"],cwd=path,check=True)
        shutil.copyfile(path/"range.pdf",OUT/"range.pdf")
        subprocess.run(["pdftocairo","-png","-singlefile","-r","160",str(OUT/"range.pdf"),str(OUT/"range")],check=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--figure",action="store_true");args=p.parse_args()
    tables()
    if args.figure:figure()
