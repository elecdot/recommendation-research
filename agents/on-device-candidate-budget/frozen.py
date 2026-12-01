"""Freeze development-only choices or replay those choices in held-out blocks."""
import argparse
import csv
from dataclasses import replace
from collections import defaultdict
from pathlib import Path

from design import (BUDGETS,SERVERS,accuracy,best,challenger_grid,choose_server,
                    layout_grid,pruning_grid,static_grid,summaries)
from run import HERE, Layout, KINDS, replay
from snapshots import WINDOWS

CHOICES = HERE / "choices.csv"
PRIMARY = 1024


def from_native(line):
    name, kind, b, fraction, d, promote, *flags=line.split()
    numbers=list(map(int,flags))
    repeat,shuffle,shared,cloud,history,exclude=map(bool,numbers[:6])
    c=Layout(KINDS[int(kind)],int(b),int(fraction),int(d),int(promote),
             repeat,shuffle,shared,cloud,history,exclude,*numbers[6:])
    assert c.name==name
    return c


def freeze():
    rows=[]
    for ds in WINDOWS:
        server=choose_server(ds)
        candidates=layout_grid(ds)+challenger_grid(ds)+pruning_grid(ds)
        metrics={}
        for tag in ["layouts","challengers","pruning"]:
            metrics.update(summaries(ds,tag))
        static={s:summaries(ds,"static-"+s) for s in SERVERS}
        for b in BUDGETS:
            for regime in ["packet","browsed"]:
                eligible=lambda c: c.budget==b and (regime=="browsed" or not c.history_open)
                def add(role,c,s=server):
                    rows.append((ds,b,regime,role,s,c.native()))
                def pick(families, source=candidates):
                    return best([c for c in source if eligible(c) and c.kind in families and not c.cloud],metrics)
                static_pool=[c for c in static_grid() if eligible(c)]
                def where_best(pool):
                    pairs=[(s,best(pool,static[s])) for s in SERVERS]
                    return max(pairs,key=lambda p:(*accuracy(static[p[0]][p[1].name]),
                               -static[p[0]][p[1].name]["bytes"]/static[p[0]][p[1].name]["packets"],p[0]))
                s0,static_win=where_best(static_pool)
                add("static",static_win,s0)
                edge_families={"local","branch","dictionary"}
                unpruned=pick(edge_families,[c for c in candidates if not c.pruning])
                guard=accuracy(metrics[unpruned.name])[1]-.003
                graph=pick(edge_families,[c for c in candidates if accuracy(metrics[c.name])[1]>=guard])
                add("routed",graph)
                if b!=PRIMARY: continue
                sp,plain=where_best([c for c in static_pool if c.kind=="ids"])
                add("plain",plain,sp)
                add("global_factors",pick({"embedding"}))
                adaptive=pick({"conditional_embedding"})
                add("local_factors",adaptive)
                add("same_factor_layout_global",replace(adaptive,kind="embedding"))
                for kind in ["local","branch","dictionary"]:
                    add("best_"+kind,pick({kind},[c for c in candidates if not c.pruning]))
                add("best_unpruned",unpruned)
                add("set_prune_matched",replace(unpruned,pruning=1))
                add("order_prune_matched",replace(unpruned,pruning=2))
                add("no_routing",replace(graph,control=1))
                add("no_fresh",replace(graph,control=2))
                add("shuffle",replace(graph,shuffle=True))
                add("other_relation",replace(graph,shared=not graph.shared))
                add("transfer_server",graph,s0)
                add("graph_on_knn",graph,"knn")
                # A connected comparator can use all observed IDs and request once per click.
                cloud_candidates=[c for c in candidates if c.cloud and eligible(replace(c,budget=b))]
                add("fresh_cloud",best(cloud_candidates,metrics))
                direct_cloud=Layout("ids",256,depth=3,cloud=True,repeat=ds!="globo",exclude=ds=="globo")
                add("fresh_cloud_direct",direct_cloud,"direct")
    with CHOICES.open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["dataset","cap","eligibility","role","server","native_layout"])
        writer.writerows(rows)


def read_choices(ds):
    with CHOICES.open() as f:
        return {(int(r["cap"]),r["eligibility"],r["role"]):(r["server"],from_native(r["native_layout"]))
                for r in csv.DictReader(f) if r["dataset"]==ds}


def confirm(ds,mode):
    choices=read_choices(ds)
    by_server=defaultdict(dict)
    sensitivity={"static","routed","plain","global_factors","local_factors","best_local","best_branch","best_dictionary"}
    for (b,regime,role),(server,c) in choices.items():
        if mode!="main" and (b!=PRIMARY or role not in sensitivity): continue
        by_server[server][c.name]=c
    for origin in WINDOWS[ds][4]:
        for server,group in sorted(by_server.items()):
            limit = 0 if mode=="main" else 5000
            asset = {"side16":16,"side64":64}.get(mode,0)
            prefix = 2 if mode=="two_clicks" else 1
            replay(ds,origin,list(group.values()),f"{mode}-{server}",limit,server,asset,prefix)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["freeze","main","side16","side64","two_clicks"])
    p.add_argument("dataset",nargs="?",choices=WINDOWS)
    args=p.parse_args()
    if args.action=="freeze": freeze()
    elif args.dataset: confirm(args.dataset,args.action)
    else: p.error("specify a dataset for replay")
