"""Render the practical-effect bounds and the score-spectrum positive control."""

import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


OUT=Path(os.environ.get("LAYER_MATCHES_RESULTS",Path(__file__).resolve().parent/"results"))
COLORS={"yelp2018":"#904226","amazon-book":"#08746e","lastfm":"#6c58a0","gowalla":"#2e67a8"}
LABEL={"yelp2018":"Yelp2018","amazon-book":"Amazon-Book","lastfm":"LastFM","gowalla":"Gowalla"}


def rows(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def save(fig,stem):
    for extension in ("pdf","png"):
        metadata={"CreationDate":None,"ModDate":None} if extension=="pdf" else None
        fig.savefig(OUT/f"{stem}.{extension}",dpi=210,bbox_inches="tight",facecolor="white",metadata=metadata)
    plt.close(fig)


def effect_plot():
    r=rows("external-256-paired.csv")
    fig,ax=plt.subplots(figsize=(7.5,4.0),layout="constrained")
    y=np.arange(len(r))[::-1]
    for yy,v in zip(y,r):
        p,lo,hi=[1000*float(v[k]) for k in ("delta","lower","upper")]
        c=COLORS[v["dataset"]]
        ax.errorbar(p,yy,xerr=[[p-lo],[hi-p]],fmt="o",color=c,ecolor=c,capsize=3,ms=6,lw=1.6)
    ax.axvline(0,color="#34383b",lw=1)
    ax.axvline(1.5,color="#68625d",ls="--",lw=1.15)
    ax.set_yticks(y,[f"{LABEL[v['dataset']]}   ·   {v['depth']} hop   ·   {v['rate']} B" for v in r])
    ax.set_xlabel("Layer-aware minus pool-first NDCG@10   (× 1,000)")
    ax.grid(axis="x",alpha=.18);ax.set_axisbelow(True)
    ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(axis="y",length=0)
    ax.text(1.45,.92,"Practical margin\n+1.5",ha="right",va="top",
            transform=ax.get_xaxis_transform(),fontsize=8.5,color="#554d48")
    save(fig,"paired-effects")


def spectrum_plot():
    data=rows("spectrum.csv")
    settings=["natural","power-0.75","sqrt-spectrum","power-0.375","power-0.25","flat128"]
    fig,axes=plt.subplots(1,2,figsize=(8.3,3.6),sharey=True,layout="constrained")
    for ax,rate in zip(axes,(24,48)):
        for name in ("lastfm","gowalla","yelp2018","amazon-book"):
            x,y=[],[]
            for setting in settings:
                relevant=[r for r in data if r["dataset"]==name and r["depth"]=="3" and
                          int(r["rate"])==rate and r["setting"]==setting]
                if len(relevant)!=2:continue
                v=sorted(relevant,key=lambda r:int(r["channels"]))
                x.append(100*float(v[0]["best_rank64_discard"]))
                y.append(100*(float(v[1]["overlap"])-float(v[0]["overlap"])))
            if x: ax.plot(x,y,marker="o",ms=3.5,lw=1.45,color=COLORS[name],label=LABEL[name])
        ax.axhline(0,lw=.9,color="#34383b");ax.grid(alpha=.16);ax.spines[["top","right"]].set_visible(False)
        ax.set_title(f"{rate} bytes per item");ax.set_xlabel("Score energy beyond rank 64 (%)")
    axes[0].set_ylabel("Top-ten overlap gain from 128 dimensions\n(percentage points)")
    axes[1].legend(frameon=False,fontsize=8,loc="best")
    save(fig,"score-spectrum")


def inventory_plot():
    data=rows("inventory-curve.csv")
    fig,axes=plt.subplots(1,2,figsize=(8.2,3.6),sharey=True,layout="constrained")
    for panel,(ax,name) in enumerate(zip(axes,("yelp2018","amazon-book"))):
        ax.axhline(0,lw=1,color="#34383b");ax.axhline(1.5,lw=1,ls=":",color="#77716c")
        for offset,policy,caption,color,marker in ((-.045,"transferred","Selected at 256","#9d492a","o"),
                                                 (.045,"reselected","Selected at target size","#176a68","D")):
            line=[next(r for r in data if r["dataset"]==name and r["inventory"]==n and r["selection"]==policy)
                  for n in ("256","1024","catalog")]
            y=np.array([1000*float(r["delta"]) for r in line])
            lo=np.array([1000*float(r["lower"]) for r in line]);hi=np.array([1000*float(r["upper"]) for r in line])
            ax.errorbar(np.arange(3)+offset,y,yerr=np.vstack((y-lo,hi-y)),color=color,marker=marker,
                        ms=5,capsize=3,lw=1.6,label=caption)
        ax.set_xticks(range(3),["256","1,024","Whole catalog"]);ax.set_xlim(-.3,2.3)
        ax.set_title(LABEL[name]);ax.spines[["top","right"]].set_visible(False);ax.grid(axis="y",alpha=.16)
        if panel==0:ax.set_ylabel("Layer minus pool NDCG@10 (× 1,000)")
    axes[1].legend(loc="best",fontsize=8,frameon=False)
    save(fig,"inventory-selection")


def depth_inputs():
    data=rows("depth-source-paired.csv")
    fig,axes=plt.subplots(1,2,figsize=(7.8,3.3),sharey=True,layout="constrained")
    for panel,(ax,name) in enumerate(zip(axes,("yelp2018","amazon-book"))):
        selected={r["rival"]:r for r in data if r["dataset"]==name and r["cohort"]=="earlier" and r["seeds"]=="new"}
        line=[selected[f"fixed-drop-{i}"] for i in range(4)]
        mean=np.array([1000*float(r["delta"]) for r in line])
        lo=np.array([1000*float(r["lower"]) for r in line]);hi=np.array([1000*float(r["upper"]) for r in line])
        ax.axhline(0,color="#444444",lw=1)
        ax.errorbar(range(4),mean,yerr=[mean-lo,hi-mean],fmt="o",capsize=4,color=COLORS[name])
        ax.set_xticks(range(4));ax.set_xlim(-.45,3.45);ax.set_xlabel("Item layer replaced by its prediction")
        ax.set_title(LABEL[name]);ax.grid(axis="y",alpha=.16);ax.spines[["top","right"]].set_visible(False)
        if panel==0:ax.set_ylabel("Loss in NDCG@10 (× 1,000)")
    save(fig,"individual-depths")


def refitted_queries():
    data=rows("query-refit-paired.csv")
    fig,axes=plt.subplots(1,2,figsize=(8.0,3.5),layout="constrained",sharey=True)
    contrasts=("raw-compiler","raw-selected","raw-fidelity")
    for panel,(ax,name) in enumerate(zip(axes,("yelp2018","amazon-book"))):
        ax.axhline(0,color="#444444",lw=.9)
        ax.axhline(1.5,color="#777777",ls="--",lw=1)
        for offset,group,color,marker in ((-.04,"original","#3b697a","o"),(.04,"new","#aa5938","D")):
            subset={r["contrast"]:r for r in data if r["dataset"]==name and r["cohort"]=="all256" and r["seeds"]==group}
            values=[subset[k] for k in contrasts]
            mean=np.array([1000*float(r["delta"]) for r in values])
            lo=np.array([1000*float(r["lower"]) for r in values]);hi=np.array([1000*float(r["upper"]) for r in values])
            ax.errorbar(np.arange(3)+offset,mean,yerr=[mean-lo,hi-mean],fmt=marker+"-",capsize=3,
                        color=color,ms=4,lw=1.35,label={"original":"Original seeds","new":"New seeds"}[group])
        ax.set_title(LABEL[name]);ax.set_xticks(range(3),["Original\nquery","Selected by\nrelevance","Selected by\noverlap"])
        ax.set_xlim(-.25,2.25);ax.grid(axis="y",alpha=.16);ax.spines[["top","right"]].set_visible(False)
        if panel==0:ax.set_ylabel("Raw minus compiled NDCG@10 (× 1,000)")
    axes[1].legend(loc="upper right",frameon=False,fontsize=8)
    save(fig,"refitted-queries")


if __name__=="__main__":
    plt.rcParams.update({"font.size":10,"axes.titlesize":11,"pdf.fonttype":42})
    effect_plot();spectrum_plot();inventory_plot();depth_inputs();refitted_queries()
