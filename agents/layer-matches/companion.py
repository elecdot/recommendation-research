"""Export the mechanism, transfer, inventory and byte-level evidence for the report."""

from collections import defaultdict
import argparse
import json

import numpy as np

from data import CORPORA,FROZEN,SEEDS,model_dir
from inference import EXTERNAL,bounds
from records import RESULTS,csv_file


def mechanics():
    rows=[];cis={}
    for name in CORPORA:
        for depth in (1,3):
            groups=defaultdict(list);userdata=defaultdict(list)
            for seed in SEEDS:
                loc=model_dir(name,depth,seed)
                raw=json.loads((loc/"mechanism-test.json").read_text())
                with np.load(loc/"mechanism-test.npz") as z:
                    for r in raw:
                        key=tuple(r[k] for k in ("rate","base","cross","term","mode"))
                        groups[key].append(r)
                        if name in EXTERNAL and r["term"]=="history" and r["mode"]=="unit" and (r["base"],r["cross"]) in (
                            ("ff","ff"),("qq","qq"),("qq","ff"),("qq","fq"),("qq","qf")):
                            userdata[key].append(z["-".join(map(str,key))])
            for key,cell in groups.items():
                rate,base,cross,term,mode=key
                out=dict(dataset=name,depth=depth,rate=rate,base=base,cross=cross,term=term,mode=mode,
                         users=cell[0]["users"],delta=np.mean([c["delta"] for c in cell]),
                         min_delta=min(c["delta"] for c in cell),max_delta=max(c["delta"] for c in cell),
                         mean_gained=np.mean([c["gained"] for c in cell]),mean_lost=np.mean([c["lost"] for c in cell]),
                         beta_min=min(c["beta"] for c in cell),beta_max=max(c["beta"] for c in cell),
                         cutoff_pair_flip=sum(c["pair_flips"] for c in cell)/max(1,sum(c["comparable_pairs"] for c in cell)),
                         cutoff_pair_tie=sum(c["pair_ties"] for c in cell)/max(1,sum(c["comparable_pairs"] for c in cell)))
                rows.append(out)
                if key in userdata:
                    k=(name,depth,rate,base,cross)
                    cis[k]=np.mean(np.stack(userdata[key]).astype(float),axis=0)
    csv_file(RESULTS/"mechanism.csv",rows)
    rows=[]
    for k,v in bounds(cis).items():
        rows.append(dict(dataset=k[0],depth=k[1],rate=k[2],base=k[3],cross=k[4],**v))
    csv_file(RESULTS/"mechanism-bounds.csv",rows)


def deployments():
    selections=[];source=[];controls=[];spectrum=[]
    for name in CORPORA:
        for depth in (1,3):
            for seed in SEEDS:
                folder=model_dir(name,depth,seed)
                for rate in (24,48):
                    rec=json.loads((FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json").read_text())
                    for policy,choice in rec["primary"].items():
                        d=rec["methods"][choice]
                        selections.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,policy=policy,
                                               method=choice,bytes=d["bytes"],one_query=d["one_query"],
                                               select=d["select"],packed_hash=d["hash"]))
                    ext=json.loads((folder/f"extended-{rate}.json").read_text())
                    for c in ext["candidates"]:
                        if c["group"]=="compiled" and c["name"].endswith("reduced"):
                            source.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,teacher=c["name"],
                                               discarded_energy=c["discarded_energy"]))
                    post=json.loads((folder/f"postcompile-{rate}.json").read_text())
                    for weighting in ("uniform","weighted"):
                        selected=next(x for x in post["candidates"] if x["name"].startswith(weighting+"-plain-"))
                        source.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,teacher="final-layer-"+weighting,
                                           discarded_energy=selected["discard"]))
                    controls+=json.loads((folder/f"exposure-audit-{rate}.json").read_text())
                if seed==2020:
                    spectrum+=json.loads((folder/"spectrum-test.json").read_text())
    csv_file(RESULTS/"selected.csv",selections)
    csv_file(RESULTS/"score-rank.csv",source)
    csv_file(RESULTS/"allocation-audit.csv",controls)
    csv_file(RESULTS/"spectrum.csv",spectrum)


def paired_inventory(temporal=False):
    rows=[];celldata={}
    domains=("retail-time",) if temporal else CORPORA
    for name in domains:
        for depth in (1,3):
            for rate in (24,48):
                vals=defaultdict(list); prices=defaultdict(list)
                for seed in SEEDS:
                    loc=model_dir(name,depth,seed)
                    if temporal:
                        with np.load(loc/f"september-{rate}.npz") as z:
                            for key in ("pool","layer","compiled","cloud"):
                                vals[key].append(z[key+"_ndcg"])
                            cov=float(np.mean(z["covered"]/z["positives"]))
                        ref=json.loads((FROZEN/f"temporal-L{depth}-s{seed}-{rate}.json").read_text())
                        for key in ("pool","layer","compiled"):prices[key].append(ref["choices"][key]["bytes"])
                    else:
                        info=json.loads((loc/f"catalog-{rate}.json").read_text())
                        with np.load(loc/f"catalog-{rate}.npz") as z:
                            for key in ("pool","layer","one","pool-cap","layer-cap"):
                                h=info["roles"][key]
                                vals[key].append(z[h+"__ndcg"]);prices[key].append(info["bytes"][h])
                            vals["float"].append(z["float__ndcg"])
                        cov=1.
                key=name,depth,rate
                out=dict(dataset=name,depth=depth,rate=rate,users=len(vals["pool"][0]),coverage=cov)
                for role,r in vals.items():
                    out[role]=float(np.mean(r))
                    if prices[role]:out[role+"_min_bytes"]=min(prices[role]);out[role+"_max_bytes"]=max(prices[role])
                rows.append(out)
                if temporal or name in EXTERNAL:
                    celldata[key]=np.mean(np.stack(vals["layer"]).astype(float)-np.stack(vals["pool"]),axis=0)
    tag="temporal" if temporal else "catalog"
    csv_file(RESULTS/f"{tag}-quality.csv",rows)
    csv_file(RESULTS/f"{tag}-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],**v) for k,v in bounds(celldata).items()])


def evidence():
    rows=[]
    for name in CORPORA:
        for depth in (1,3):
            for seed in SEEDS:
                folder=model_dir(name,depth,seed)
                for rate in (24,48):
                    for size in (256,1024):
                        path=folder/f"score-test-{size}-{rate}.json"
                        d=json.loads(path.read_text())
                        for h,p in d["payloads"].items():
                            rows.append(dict(dataset=name,depth=depth,seed=seed,rate=rate,inventory=size,
                                             users=d["users"],packed_model=h,bytes=p["bytes"],
                                             ranked_decodes=p["decoded_blocks"],hashed_blocks=p["hashed_blocks"],
                                             stream_sha256=p["stream_sha256"],result_sha256=d["outputs_sha256"]))
    csv_file(RESULTS/"packet-audit.csv",rows)


def profiles_and_routes():
    symmetric,route={},{}
    summary=[]
    for name in CORPORA:
        for depth in (1,3):
            for rate in (24,48):
                levels=defaultdict(list);deltas=defaultdict(list)
                for seed in SEEDS:
                    loc=model_dir(name,depth,seed)
                    with np.load(loc/f"profile-{rate}.npz") as z:
                        for f in ("layer","pool","compile"):
                            levels[f].append(z[f+"_ndcg"])
                    proof=json.loads((loc/f"score-test-256-{rate}.json").read_text())
                    with np.load(loc/f"score-test-256-{rate}.npz") as z:
                        for first in ("route-route","exposure"):
                            for second in ("matched-refine","matched-detail","matched-shuffle" if first=="route-route" else "exposure-shuffle","tagpool"):
                                a,b=[proof["methods"][k]+"__ndcg" for k in (first,second)]
                                deltas[first+"-vs-"+second].append(z[a]-z[b])
                k=name,depth,rate
                row=dict(dataset=name,depth=depth,rate=rate,users=len(levels["layer"][0]),bytes=16+rate+256*(4+rate))
                for f,values in levels.items():row[f]=np.mean(values)
                summary.append(row)
                if name in EXTERNAL:
                    symmetric[k]=np.mean(np.stack(levels["layer"]).astype(float)-np.stack(levels["pool"]),axis=0)
                    for comp,vals in deltas.items():route[(*k,comp)]=np.mean(np.stack(vals).astype(float),axis=0)
    csv_file(RESULTS/"profile-quality.csv",summary)
    csv_file(RESULTS/"profile-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],**v) for k,v in bounds(symmetric).items()])
    csv_file(RESULTS/"route-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],contrast=k[3],**v) for k,v in bounds(route).items()])


def published_models():
    rows=[]; contrasts={}
    for name in CORPORA:
        for dim in (32,96):
            rate=3*(4+dim//8)
            loc=model_dir(name,2,2020,dim)
            rec=json.loads((loc/"published.json").read_text())
            with np.load(loc/"published-test.npz") as z:
                row=dict(dataset=name,depth=2,dim=dim,seed=2020,rate=rate,bytes=rec["bytes"],users=len(z["users"]),
                         teacher_step=rec["teacher_step"],student_step=rec["student_step"])
                for f in ("native","pooled","pooled_best","pool","layer","compile"):
                    row[f]=float(z[f+"_ndcg"].mean());row[f+"_recall"]=float(z[f+"_recall"].mean())
                if name in EXTERNAL:
                    for rival in ("pooled","pooled_best","pool","compile"):
                        contrasts[name,rate,rival]=z["native_ndcg"].astype(float)-z[rival+"_ndcg"]
                rows.append(row)
    csv_file(RESULTS/"published-quality.csv",rows)
    csv_file(RESULTS/"published-paired.csv",[dict(dataset=k[0],rate=k[1],rival=k[2],**v) for k,v in bounds(contrasts).items()])


def reachable():
    ideal=np.r_[0.,np.cumsum(1/np.log2(np.arange(2,12)))]
    rows=[];diffs={}
    for name in CORPORA:
        for d in (1,3):
            for rate in (24,48):
                a=[];b=[]
                for seed in SEEDS:
                    loc=model_dir(name,d,seed)
                    proof=json.loads((loc/f"score-test-256-{rate}.json").read_text())
                    with np.load(loc/f"score-test-256-{rate}.npz") as z:
                        seen=z["covered"];mask=seen>0
                        maximum=ideal[np.minimum(seen,10)]/ideal[np.minimum(z["positives"],10)]
                        a.append(z[proof["roles"]["layer"]+"__ndcg"][mask]/maximum[mask])
                        b.append(z[proof["roles"]["pool"]+"__ndcg"][mask]/maximum[mask])
                rows.append(dict(dataset=name,depth=d,rate=rate,users=len(mask),reachable_users=int(mask.sum()),
                                 reachable_fraction=mask.mean(),mean_oracle_ndcg=maximum.mean(),
                                 conditional_layer=np.mean(a),conditional_pool=np.mean(b)))
                if name in EXTERNAL:diffs[name,d,rate]=np.mean(np.stack(a)-np.stack(b),axis=0)
    csv_file(RESULTS/"coverage-quality.csv",rows)
    csv_file(RESULTS/"coverage-paired.csv",[dict(dataset=k[0],depth=k[1],rate=k[2],**v) for k,v in bounds(diffs).items()])


def matched_inventory_interaction():
    rows=[];intervals=[]
    for size in ("1024","catalog"):
        changes={}
        for name in EXTERNAL:
            for depth in (1,3):
                for rate in (24,48):
                    diffs=[]
                    for seed in SEEDS:
                        folder=model_dir(name,depth,seed)
                        small=json.loads((folder/f"score-test-256-{rate}.json").read_text())
                        p=folder/(f"catalog-{rate}" if size=="catalog" else f"score-test-1024-{rate}")
                        large=json.loads(p.with_suffix(".json").read_text())
                        with np.load(folder/f"score-test-256-{rate}.npz") as a,np.load(p.with_suffix(".npz")) as b:
                            n=len(b["users"]);np.testing.assert_array_equal(a["users"][:n],b["users"])
                            lo=a[small["roles"]["layer"]+"__ndcg"][:n].astype(float)-a[small["roles"]["pool"]+"__ndcg"][:n]
                            hi=b[large["roles"]["layer"]+"__ndcg"].astype(float)-b[large["roles"]["pool"]+"__ndcg"]
                            diffs.append(hi-lo)
                            rows.append(dict(dataset=name,depth=depth,rate=rate,seed=seed,inventory=size,users=n,
                                             same_users_256=lo.mean(),same_users_target=hi.mean(),interaction=(hi-lo).mean()))
                    changes[name,depth,rate]=np.mean(diffs,axis=0)
        intervals += [dict(dataset=k[0],depth=k[1],rate=k[2],inventory=size,**v) for k,v in bounds(changes).items()]
    csv_file(RESULTS/"matched-inventory-seeds.csv",rows);csv_file(RESULTS/"matched-inventory-paired.csv",intervals)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core-only",action="store_true")
    args=parser.parse_args()
    mechanics();deployments();paired_inventory();paired_inventory(True);profiles_and_routes();reachable();matched_inventory_interaction();evidence()
    if not args.core_only:published_models()
