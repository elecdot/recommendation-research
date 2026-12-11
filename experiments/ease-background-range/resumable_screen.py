"""Run the same locked screen, checkpointing exact groups of score lines inside a world."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import screen
from margins import digest_matrix
from workspace import CACHE,HERE,OUT,SETTINGS,digest,read_json,write_json


def train_one(setting):
    original=screen.evalmap
    root=CACHE/setting/"screen-chunks";root.mkdir(parents=True,exist_ok=True)
    implementation=screen.implementation()
    def checkpointed(sc,fold,table,scale,rr,limit=False,native=False):
        config=dict(setting=setting,scale=float(scale),limit=limit,native=native,code=implementation,
                    table=sha256(np.ascontiguousarray(table).tobytes()).hexdigest(),
                    history=digest_matrix(fold.h),targets=digest_matrix(fold.y))
        ordered=sorted(rr)
        # Splitting can only alter which redundant candidates get pruned. Every
        # retained score is computed on the same users, catalog and original lines.
        full=[{} for _ in range(1+int(limit))]
        for start in range(0,len(ordered),384):
            chunk=ordered[start:start+384]
            prefix=sha256(json.dumps([config,chunk],sort_keys=True).encode()).hexdigest()
            path=root/(prefix+".json")
            if path.exists():
                saved=read_json(path)
            else:
                values=original(sc,fold,table,scale,chunk,limit=limit,native=native)
                saved={"key":prefix,"scores":[[scores[r] for r in chunk] for scores in values]}
                write_json(path,saved)
            assert saved["key"]==prefix and len(saved["scores"])==len(full)
            for out,seq in zip(full,saved["scores"]):
                assert len(seq)==len(chunk) and np.isfinite(seq).all()
                out.update(zip(chunk,seq))
            if len(ordered)>768:
                print(setting,"screened",min(start+len(chunk),len(ordered)),"of",len(ordered),flush=True)
        return [{r:s[r] for r in rr} for s in full]
    try:
        screen.evalmap=checkpointed
        screen.train(setting)
    finally:
        screen.evalmap=original
    write_json(root/"run.json",{"setting":setting,"runner_sha256":digest(HERE/"resumable_screen.py"),
               "chunk_size":384,"screen_lock":digest(OUT/"screen"/setting/"lock.json")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("settings",nargs="+");args=p.parse_args()
    assert all(s in SETTINGS for s in args.settings)
    for s in args.settings:train_one(s)
