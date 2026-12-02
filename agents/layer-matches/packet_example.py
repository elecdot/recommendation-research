"""Export or decode two real, equally sized recommendation blocks."""

import argparse
from hashlib import sha256
import json

import numpy as np

from data import ART,FROZEN,check_frozen,model_dir
from deployment import Portable,score_block
from records import RESULTS


def describe(payload):
    ids,scores=score_block(payload)
    order=np.lexsort((ids,-scores))[:10]
    return dict(bytes=len(payload),sha256=sha256(payload).hexdigest(),top10=ids[order].tolist())


def main(write):
    folder=RESULTS/"example";folder.mkdir(parents=True,exist_ok=True)
    info={}
    if write:
        source=FROZEN/"yelp2018-L1-s2020-24.json";check_frozen(source)
        rec=json.loads(source.read_text())
        with np.load(ART/"yelp2018/candidates-test.npz") as z:
            uid=z["users"][0];ids=np.sort(z["rank"][0,:256])
        for role in ("pool","layer"):
            h=rec["methods"][rec["primary"][role]]["hash"]
            packed=Portable.load(model_dir("yelp2018",1,2020)/"packets"/(h+".npz")).block(uid,ids)
            (folder/f"{role}.bin").write_bytes(packed)
            info[role]=dict(nominee=rec["primary"][role],**describe(packed))
        (folder/"expected.json").write_text(json.dumps(info,indent=2)+"\n")
    else:
        metadata=json.loads((folder/"expected.json").read_text())
        for role in ("pool","layer"):
            info[role]=dict(nominee=metadata[role]["nominee"],**describe((folder/f"{role}.bin").read_bytes()))
        assert info==metadata
    print(json.dumps(info,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--export",action="store_true");main(p.parse_args().export)
