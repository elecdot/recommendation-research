"""Compare released daily item support with the fixed-uniform-iid reference."""

import csv
from collections import Counter, defaultdict
import numpy as np

from kuairand_data import DATA, FOLD, RANDOM, N_ITEMS
from paired_results import paired, read, write_rows


def main():
    videos=defaultdict(set)
    counts=defaultdict(int)
    labels=Counter()
    rebuilt={}
    with (DATA/RANDOM).open(encoding="utf-8",newline="") as stream:
        for row in csv.DictReader(stream):
            if row["tab"]=="1":
                labels["all_tab1"]+=1
                played,duration=int(row["play_time_ms"]),int(row["duration_ms"])
                valid=played>=0 and duration>0
                target=int(played>=min(duration,18000)) if valid else -1
                labels["invalid_duration_or_play"]+=int(not valid)
                labels["valid_but_different"]+=int(valid and target!=int(row["long_view"]))
                user=int(row["user_id"])
                if row["date"]>="20220502" and FOLD[user]>=6:
                    key=(user,int(row["time_ms"]),int(row["video_id"]))
                    if key in rebuilt and rebuilt[key]!=target:
                        target=-1
                    rebuilt[key]=target
            if not "20220502"<=row["date"]<="20220508":
                continue
            for entry in (("all","tab1") if row["tab"]=="1" else ("all",)):
                key=(row["date"],entry)
                counts[key]+=1
                videos[key].add(int(row["video_id"]))
    results=[]
    for (date,entry),n in sorted(counts.items()):
        active=videos[date,entry]
        expected=N_ITEMS*(1-(1-1/N_ITEMS)**n)
        results.append(dict(date=date,entry=entry,rows=n,distinct=len(active),
                            absent=N_ITEMS-len(active),fixed_uniform_expected=expected))
    write_rows("random-log-support.csv",results)
    write_rows("long-label-audit.csv",[dict(labels)])
    sensitivity=[]
    for cohort in ("confirmation","replication"):
        z=read(cohort,"RR")
        def lookup(t,v):
            return np.fromiter((rebuilt[(u,ts,i)] for u,ts,i in zip(z["u"],t,v)),dtype=int)
        a=lookup(z["a_time"],z["anchor"])
        b=lookup(z["b_time"],z["b"])
        c=lookup(z["c_time"],z["c"])
        mask=(a==z["anchor_y"])&(b>=0)&(c>=0)
        for endpoint,table in (("released",z),("rebuilt",dict(z,b_y=b,c_y=c))):
            for model,base in (("audience","content"),("compact","state"),("always","pair_prior"),
                               ("always","compact")):
                sensitivity.append(dict(cohort=cohort,target=endpoint,model=model,base=base,
                                        **paired(table,model,base,1,mask)))
    write_rows("long-label-sensitivity.csv",sensitivity)


if __name__=="__main__":
    main()
