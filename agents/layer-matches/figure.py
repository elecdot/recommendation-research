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
        fig.savefig(OUT/f"{stem}.{extension}",dpi=210,bbox_inches="tight",facecolor="white")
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
    ax.axvline(1.5,color="#68625d",ls="--",lw=1.15,label="Practical margin  +1.5")
    ax.set_yticks(y,[f"{LABEL[v['dataset']]}   ·   {v['depth']} hop   ·   {v['rate']} B" for v in r])
    ax.set_xlabel("Layer-aware minus pool-first NDCG@10   (× 1,000)")
    ax.grid(axis="x",alpha=.18);ax.set_axisbelow(True)
    ax.spines[["top","right","left"]].set_visible(False);ax.tick_params(axis="y",length=0)
    ax.legend(loc="best",frameon=False,fontsize=9)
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


if __name__=="__main__":
    plt.rcParams.update({"font.size":10,"axes.titlesize":11,"pdf.fonttype":42})
    effect_plot();spectrum_plot()
