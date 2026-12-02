"""Register an independent fit, compare scientific outcomes, or package exact replay inputs."""

import argparse
import csv
from datetime import datetime,timezone
from hashlib import file_digest,sha256
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from data import ART,CORPORA,FROZEN,HERE,SEEDS,model_dir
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
                 "catalog-paired.csv","temporal-paired.csv","published-paired.csv","disjoint-paired.csv","combined-paired.csv",
                 "catalog-reselected-paired.csv","inventory1024-reselected-paired.csv","catalog-pq-paired.csv","temporal-inventory-paired.csv",
                 "cloud-order-paired.csv","combined-menu-replication.csv","combined-strata-replication.csv",
                 "music-transfer-paired.csv","depth-source-paired.csv","cloud-order-earlier-paired.csv",
                 "target-shift-paired.csv","four-compile-paired.csv","query-refit-paired.csv"):
        with (HERE/"results"/name).open() as f: original=list(csv.DictReader(f))
        with (RESULTS/name).open() as f: new=list(csv.DictReader(f))
        assert len(original)==len(new)
        for x,y in zip(original,new):
            ids=[k for k in ("dataset","depth","rate","rival","analysis","contrast","group","cohort","seeds") if k in x]
            assert all(x[k]==y[k] for k in ids)
            rows.append(dict(table=name,cell="/".join(x[k] for k in ids),reported=float(x["delta"]),
                             regenerated=float(y["delta"]),difference=float(y["delta"])-float(x["delta"]),
                             reported_upper=float(x["upper_one_sided"]),regenerated_upper=float(y["upper_one_sided"])))
    csv_file(RESULTS/"replication-comparison.csv",rows)
    print("Largest absolute effect discrepancy:",max(abs(r["difference"]) for r in rows))


def verify_results():
    """Compare every cell in every published CSV against a separate packet replay."""
    reference = HERE / "results"
    if RESULTS.resolve() == reference.resolve():
        raise ValueError("an independent results directory is required")
    tables = []
    for path in sorted(reference.glob("*.csv")):
        regenerated = RESULTS / path.name
        with path.open() as left, regenerated.open() as right:
            original, replay = csv.DictReader(left), csv.DictReader(right)
            if original.fieldnames != replay.fieldnames:
                raise ValueError(f"column mismatch in {path.name}")
            rows = fields = changed = text_changes = 0
            largest = 0.
            examples = []
            for row, (a, b) in enumerate(zip(original, replay, strict=True), start=1):
                rows += 1
                for key in a:
                    fields += 1
                    if a[key] == b[key]:
                        continue
                    changed += 1
                    try:
                        difference = abs(float(a[key]) - float(b[key]))
                        if not math.isfinite(difference):
                            raise ValueError("nonfinite difference")
                        largest = max(largest, difference)
                    except ValueError:
                        text_changes += 1
                    if len(examples) < 3:
                        examples.append(dict(row=row, column=key, original=a[key], replay=b[key]))
        tables.append(dict(table=path.name, rows=rows, fields=fields, differing_fields=changed,
                           categorical_differences=text_changes, max_numeric_difference=largest, examples=examples))
    summary = dict(tables=len(tables), rows=sum(t["rows"] for t in tables),
                   fields=sum(t["fields"] for t in tables),
                   exactly_equal_tables=sum(t["differing_fields"] == 0 for t in tables),
                   max_numeric_difference=max(t["max_numeric_difference"] for t in tables),
                   categorical_differences=sum(t["categorical_differences"] for t in tables),
                   archive=json.loads((reference / "replay-bundle.json").read_text()), comparisons=tables)
    with (RESULTS / "replication-comparison.csv").open() as stream:
        paired = list(csv.DictReader(stream))
    summary["paired_rows"] = len(paired)
    summary["max_paired_effect_difference"] = max(abs(float(r["difference"])) for r in paired)
    summary["max_paired_upper_difference"] = max(abs(float(r["regenerated_upper"])-float(r["reported_upper"])) for r in paired)
    companions = ["data.json", "music-data.json", "temporal-data.json", "audit.json"]
    companions.extend(str(p.relative_to(reference)) for p in sorted((reference / "example").iterdir()))
    summary["byte_identical_companions"] = {name: digest(reference / name) == digest(RESULTS / name)
                                             for name in companions}
    (RESULTS / "replay-verification.json").write_text(json.dumps(summary, indent=2) + "\n")
    print({k: v for k, v in summary.items() if k not in ("comparisons", "archive")})


def verify_inputs(extracted):
    if extracted.resolve() == ART.resolve():
        raise ValueError("independent extraction required")
    tree = sha256()
    paths = replay_files()
    for path in paths:
        rel = path.relative_to(ART)
        original = digest(path)
        if digest(extracted / rel) != original:
            raise ValueError(f"changed input {rel}")
        tree.update(rel.as_posix().encode() + b"\0" + bytes.fromhex(original))
    evidence = dict(files=len(paths), bytes=sum(p.stat().st_size for p in paths), tree_sha256=tree.hexdigest(),
                    archive_sha256=json.loads((HERE / "results/replay-bundle.json").read_text())["sha256"])
    (extracted / "replay-input-verification.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(evidence)


def replay_files():
    paths={ART/"opening-reference.pth"}
    for ds in (*CORPORA,"retail-time"):
        source=ART/ds
        for name in ("data.json","fit.npz","val.npz","test.npz","roles.npy","cloud.npz",
                     "candidates-cal.npz","candidates-select.npz","candidates-test.npz"):
            paths.add(source/name)
        if ds=="retail-time":
            paths.update([source/"val-counts.npy",source/"test-counts.npy"])
        else:paths.add(source/"train-pool.npy")
        if ds in ("yelp2018","amazon-book"):
            paths.update((source/"candidates-disjoint.npz",source/"candidates-disjoint-1024.npz",
                          source/"cloud-order-users.npz",source/"four-official-users.npz"))
        for depth in (1,3):
            for seed in SEEDS:
                folder=model_dir(ds,depth,seed)
                paths.update([folder/"base.npy",folder/"train.json"])
                if ds in ("yelp2018","amazon-book") and depth==1:
                    pq=json.loads((FROZEN/f"catalog-pq-{ds}-s{seed}.json").read_text())
                    paths.update(folder/c["file"] for c in pq["choices"].values())
                for rate in (24,48):
                    if ds=="retail-time":
                        rec=json.loads((FROZEN/f"temporal-L{depth}-s{seed}-{rate}.json").read_text())
                        paths.update(folder/v["file"] for v in rec["choices"].values())
                        continue
                    rec=json.loads((FROZEN/f"{ds}-L{depth}-s{seed}-{rate}.json").read_text())
                    paths.update(folder/"packets"/(v["hash"]+".npz") for v in rec["methods"].values())
                    for name in ("search","extended","routing","exposure","postcompile"):
                        paths.add(folder/f"{name}-{rate}.json")
        if ds in CORPORA:
            for d in (32,96):
                folder=model_dir(ds,2,2020,d)
                paths.update(folder/n for n in ("published.json","published-native.npz","published-fused.npz","published-fused-best.npz"))
        if ds in ("yelp2018","amazon-book"):
            for seed in (*SEEDS,2041,2048,2055):
                folder=model_dir(ds,3,seed)
                record=json.loads((FROZEN/f"depth-source-{ds}-s{seed}.json").read_text())
                paths.update(folder/c["file"] for c in record["choices"].values())
                compiled=json.loads((FROZEN/f"four-compile-{ds}-s{seed}.json").read_text())
                paths.update(folder/c["file"] for c in compiled["choices"].values())
                query=json.loads((FROZEN/f"query-refit-{ds}-s{seed}.json").read_text())
                paths.update(folder/c["file"] for c in query["choices"].values())
                paths.update([folder/"base.npy",folder/"train.json"])
    source=ART/"lastfm360"
    for name in ("data.json","fit.npz","val.npz","test.npz","roles.npy","val-counts.npy","test-counts.npy",
                 "cloud.npz","candidates-cal.npz","candidates-select.npz","candidates-test.npz"):
        paths.add(source/name)
    for seed in SEEDS:
        folder=model_dir("lastfm360",1,seed)
        paths.update([folder/"base.npy",folder/"train.json"])
        record=json.loads((FROZEN/f"lastfm360-L1-s{seed}-48.json").read_text())
        paths.update(folder/"packets"/(c["hash"]+".npz") for c in record["methods"].values())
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
    p.add_argument("action",choices=("seal","compare","bundle","verify-results","verify-inputs"))
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.action=="seal":seal()
    elif a.action=="compare":compare()
    elif a.action=="verify-results":verify_results()
    elif a.action=="verify-inputs":
        if not a.output:p.error("--output must name the independent extracted directory")
        verify_inputs(a.output)
    else:bundle(a.output or ART.parent/"layer-matches-replay.tar.zst")
