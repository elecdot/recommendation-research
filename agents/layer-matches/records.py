"""Export compact provenance and validation evidence from regenerated artifacts."""

import csv
import json
import os
from pathlib import Path

from data import ART, CORPORA, HERE, SEEDS


RESULTS = Path(os.environ.get("LAYER_MATCHES_RESULTS", HERE / "results"))


def csv_file(path, rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    RESULTS.mkdir(exist_ok=True)
    data=[json.loads((ART/name/"data.json").read_text()) for name in CORPORA]
    (RESULTS/"data.json").write_text(json.dumps(data,indent=2)+"\n")
    rows=[]
    for name in CORPORA:
        for depth in (1,3):
            for seed in SEEDS:
                folder=ART/name/f"L{depth}-d64-s{seed}"
                m=json.loads((folder/"train.json").read_text())
                assert m["config"]["maximum"]==7000
                best=next(x for x in m["history"] if x[0]==m["best_step"])
                rows.append(dict(dataset=name,depth=depth,seed=seed,best_step=best[0],
                                 stop_ndcg=best[1],stopping_users=m["stop_users"],last_step=m["history"][-1][0],
                                 batch=m["config"]["batch"],lr=m["config"]["lr"],weight_sha256=m["base_hash"]))
    csv_file(RESULTS/"training.csv",rows)
    forward=ART/"retail-time"
    if (forward/"data.json").exists():
        (RESULTS/"temporal-data.json").write_bytes((forward/"data.json").read_bytes())
        extra=[]
        for depth in (1,3):
            for seed in SEEDS:
                p=forward/f"L{depth}-d64-s{seed}"/"train.json"
                if p.exists():
                    m=json.loads(p.read_text())
                    extra.append(dict(depth=depth,seed=seed,best_step=m["best_step"],stop_users=m["stop_users"],
                                      last_step=m["history"][-1][0],weight_sha256=m["base_hash"]))
        if extra:csv_file(RESULTS/"temporal-training.csv",extra)
    print("Recorded",len(rows),"checkpoints")


if __name__ == "__main__":
    main()
