"""Register an independent fit, compare scientific outcomes, or package exact replay inputs."""

import argparse
import csv
from datetime import datetime,timezone
from hashlib import file_digest,sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile

from data import ART,CORPORA,FROZEN,HERE,ROOT,SEEDS,model_dir
from records import RESULTS,csv_file


def digest(path):
    with path.open("rb") as f:return file_digest(f,"sha256").hexdigest()


def seal():
    if FROZEN.resolve()==(HERE/"frozen").resolve():raise ValueError("the published study uses its Git seal")
    files={p.name:digest(p) for p in sorted(FROZEN.glob("*.json"))}
    if not files: raise ValueError("no independently fitted choices")
    h=sha256(json.dumps(files,sort_keys=True).encode()).hexdigest()
    record=dict(utc=datetime.now(timezone.utc).isoformat(),files=files,combined=h)
    history=ART/"registrations";history.mkdir(exist_ok=True)
    version=history/f"{h}.json"
    if not version.exists(): version.write_text(json.dumps(record,indent=2)+"\n")
    (ART/"replication-seal.json").write_bytes(version.read_bytes())
    print("Registered",len(files),"independent nominations",h)


def compare():
    rows=[]
    for name in ("external-256-paired.csv","external-1024-paired.csv","profile-paired.csv",
                 "catalog-paired.csv","temporal-paired.csv","published-paired.csv","disjoint-paired.csv","combined-paired.csv"):
        with (HERE/"results"/name).open() as f: original=list(csv.DictReader(f))
        with (RESULTS/name).open() as f: new=list(csv.DictReader(f))
        assert len(original)==len(new)
        for x,y in zip(original,new):
            ids=[k for k in ("dataset","depth","rate","rival") if k in x]
            assert all(x[k]==y[k] for k in ids)
            rows.append(dict(table=name,cell="/".join(x[k] for k in ids),reported=float(x["delta"]),
                             regenerated=float(y["delta"]),difference=float(y["delta"])-float(x["delta"]),
                             reported_upper=float(x["upper_one_sided"]),regenerated_upper=float(y["upper_one_sided"])))
    csv_file(RESULTS/"replication-comparison.csv",rows)
    print("Largest absolute effect discrepancy:",max(abs(r["difference"]) for r in rows))


def replay_files():
    paths=set()
    for ds in (*CORPORA,"retail-time"):
        source=ART/ds
        for name in ("data.json","fit.npz","val.npz","test.npz","roles.npy","cloud.npz",
                     "candidates-cal.npz","candidates-select.npz","candidates-test.npz"):
            paths.add(source/name)
        if ds=="retail-time":
            paths.update([source/"val-counts.npy",source/"test-counts.npy"])
        else:paths.add(source/"train-pool.npy")
        if ds in ("yelp2018","amazon-book"):paths.add(source/"candidates-disjoint.npz")
        for depth in (1,3):
            for seed in SEEDS:
                folder=model_dir(ds,depth,seed)
                paths.update([folder/"base.npy",folder/"train.json"])
                for rate in (24,48):
                    if ds=="retail-time":
                        rec=json.loads((FROZEN/f"temporal-L{depth}-s{seed}-{rate}.json").read_text())
                        paths.update(folder/v["file"] for v in rec["choices"].values())
                        continue
                    rec=json.loads((FROZEN/f"{ds}-L{depth}-s{seed}-{rate}.json").read_text())
                    paths.update(folder/"packets"/(v["hash"]+".npz") for v in rec["methods"].values())
                    for name in ("search","extended","routing","exposure"):
                        paths.add(folder/f"{name}-{rate}.json")
        if ds in CORPORA:
            for d in (32,96):
                folder=model_dir(ds,2,2020,d)
                paths.update(folder/n for n in ("published.json","published-native.npz","published-fused.npz","published-fused-best.npz"))
    return sorted(paths)


def bundle(target):
    paths=replay_files()
    for path in paths:
        if not path.is_file():raise FileNotFoundError(path)
    target.parent.mkdir(parents=True,exist_ok=True)
    temp=target.with_suffix(target.suffix+".pending")
    with tempfile.NamedTemporaryFile() as listing:
        listing.write(b"\0".join(str(p.relative_to(ART)).encode() for p in paths)+b"\0");listing.flush()
        tar=["tar","-C",str(ART),"--mtime=@0","--owner=0","--group=0","--numeric-owner","-cf","-","--null","-T",listing.name]
        with subprocess.Popen(tar,stdout=subprocess.PIPE) as producer, temp.open("wb") as stream:
            subprocess.run(["zstd","-T2","-3","--long=27","-c"],stdin=producer.stdout,stdout=stream,check=True)
            if producer.wait()!=0:raise RuntimeError("tar failed")
    os.replace(temp,target)
    record=dict(name=target.name,files=len(paths),raw_bytes=sum(p.stat().st_size for p in paths),
                archive_bytes=target.stat().st_size,sha256=digest(target))
    (RESULTS/"replay-bundle.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(record))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("seal","compare","bundle"));p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.action=="seal":seal()
    elif a.action=="compare":compare()
    else:bundle(a.output or ART.parent/"layer-matches-replay.tar.zst")
