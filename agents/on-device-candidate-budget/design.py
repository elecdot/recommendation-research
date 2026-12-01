"""Development decisions. All selection reads exploratory UTC blocks only."""
import argparse
import csv
from dataclasses import replace
from collections import defaultdict
from pathlib import Path
import json

from run import Layout, replay
from snapshots import ART, WINDOWS

BUDGETS = (256, 512, 1024, 2048)
SERVERS = ("direct", "shared", "future", "knn")
POLICIES = {
    "neutral": {},
    "closed": {"repeat": True},
    "open": {"repeat": True, "history_open": True},
    "exclude": {"exclude": True},
}


def baseline_grid(b=1024):
    return [Layout("ids", b, **p) for p in POLICIES.values()]


def static_grid():
    rows=[]
    for b in BUDGETS:
        rows.extend(baseline_grid(b))
        rows.extend(Layout("age_lists", b, **p) for p in POLICIES.values())
        for fraction in [25,50,75]:
            for depth in [3,8]:
                for shared in [False,True]:
                    rows.append(Layout("flat_expanded", b, fraction, depth, repeat=True, shared=shared))
    return rows


def summaries(dataset, tag):
    totals = defaultdict(lambda: defaultdict(float))
    for date in WINDOWS[dataset][3]:
        path = ART / "runs" / tag / f"{dataset}-{date}" / "summary.csv"
        for row in csv.DictReader(path.open()):
            agg = totals[row["name"]]
            for key in ["fresh_n","fresh_hit","fresh_dcg","fresh_covered","packets","bytes"]:
                agg[key] += float(row[key])
    return totals


def accuracy(row):
    return row["fresh_hit"] / row["fresh_n"], row["fresh_dcg"] / row["fresh_n"]


def choose_server(dataset):
    ranking = []
    for server in SERVERS:
        scores = summaries(dataset, "server-"+server)
        closed = max(accuracy(scores[c.name]) for c in baseline_grid() if not c.history_open)
        opened = max(accuracy(scores[c.name]) for c in baseline_grid())
        ranking.append(((closed[0]+opened[0])/2,(closed[1]+opened[1])/2,server))
    return max(ranking)[2]


def layout_grid(dataset):
    # Include all simple history policies. Repeat handling in the learned methods is chosen
    # on development, including the ability to display previously browsed items on retail.
    policies = ["neutral","exclude"] if dataset=="globo" else ["neutral","closed","open"]
    configs = []
    for b in BUDGETS:
        configs.extend(baseline_grid(b))
        for p in policies:
            kwargs = POLICIES[p]
            for kind in ("local","branch","dictionary"):
                for fraction in (25,50,75):
                    for depth in (3,8):
                        for shared in (False,True):
                            configs.append(Layout(kind,b,fraction,depth,depth,shared=shared,**kwargs))
            for depth in (4,8,16,32):
                for fraction in (0,50):
                    for promote in (3,8):
                        configs.append(Layout("embedding",b,fraction,depth,promote,**kwargs))
    for mode in policies:
        for depth in (1,3):
            configs.append(Layout("ids",256,depth=depth,cloud=True,**POLICIES[mode]))
    return configs


def challenger_grid(dataset):
    configs=[]
    policies = ["neutral","exclude"] if dataset=="globo" else ["closed","open"]
    for b in BUDGETS:
        for policy in policies:
            kwargs=POLICIES[policy]
            configs.append(Layout("age_lists",b,**kwargs))
            for fraction in [25,50,75]:
                for depth in [3,8]:
                    for shared in [False,True]:
                        configs.append(Layout("flat_expanded",b,fraction,depth,shared=shared,**kwargs))
            for depth in [4,8]:
                for fraction in [0,50]:
                    for promote in [3,8]:
                        configs.append(Layout("conditional_embedding",b,fraction,depth,promote,**kwargs))
    return configs


def best(configs, scores):
    # Prefer a smaller payload when both ranking metrics tie.
    return max(configs, key=lambda c:(*accuracy(scores[c.name]),
                                     -scores[c.name]["bytes"]/scores[c.name]["packets"], c.name))


def pruning_grid(dataset):
    scores=summaries(dataset,"layouts")
    previous=layout_grid(dataset)
    configs={}
    for b in BUDGETS:
        for family in ["local","dictionary","branch"]:
            for opened in (False, True):
                eligible=[c for c in previous if c.kind==family and c.budget==b and (opened or not c.history_open)]
                winner=best(eligible,scores)
                for mode in (1,2):
                    for fraction in {winner.base,50}:
                        cfg=replace(winner,pruning=mode,base=fraction)
                        configs[cfg.name]=cfg
    return list(configs.values())


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["servers","layouts","challengers","pruning","static"])
    p.add_argument("dataset",choices=WINDOWS)
    args=p.parse_args()
    ds=args.dataset
    if args.stage in ("servers","static"):
        for server in SERVERS:
            for date in WINDOWS[ds][3]:
                if args.stage=="servers":
                    replay(ds,date,baseline_grid(),"server-"+server,12000,server)
                else:
                    replay(ds,date,static_grid(),"static-"+server,4000,server)
        if args.stage=="servers": print("Selected server", ds, choose_server(ds),flush=True)
    else:
        server=choose_server(ds)
        configs={"layouts":layout_grid,"challengers":challenger_grid,"pruning":pruning_grid}[args.stage](ds)
        for date in WINDOWS[ds][3]:
            replay(ds,date,configs,args.stage,4000,server)
