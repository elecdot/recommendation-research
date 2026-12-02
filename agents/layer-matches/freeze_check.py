"""Authenticate the complete primary field before any external evaluation."""

from hashlib import sha256
import json

from data import ART,CORPORA,FROZEN,SEEDS,model_dir
from deployment import Portable
from nominate import digest,fingerprint
from records import RESULTS


def main():
    files=[];selected=0;checked={};bydomain={}
    for name in CORPORA:
        n=0
        for depth in (1,3):
            for seed in SEEDS:
                folder=model_dir(name,depth,seed)
                for rate in (24,48):
                    file=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
                    small=FROZEN/f"profile-{file.name}"
                    record=json.loads(file.read_text());profile=json.loads(small.read_text())
                    assert profile["parent"]==digest(file)
                    assert record["postcompile_file"]==digest(folder/f"postcompile-{rate}.json")
                    for cost,field in ((16+256+256*(4+rate),"layer"),(16+256+256*(4+rate),"pool")):
                        assert record["methods"][record["primary"][field]]["bytes"]==cost
                    for obj in record["methods"].values():
                        p=folder/"packets"/(obj["hash"]+".npz")
                        if p not in checked:
                            physical=Portable.load(p)
                            assert fingerprint(physical)==obj["hash"]
                            checked[p]=len(physical.block(0,list(range(256))))
                        assert checked[p]==obj["bytes"]
                    for c in profile["choices"].values():
                        assert c["bytes"]==16+rate+256*(4+rate)
                    files.extend((file,small));n+=1;selected+=len(record["methods"])
        bydomain[name]=n
    for path in sorted(FROZEN.glob("temporal-*.json")):
        files.append(path)
    assert len(files)==108
    joint=sha256()
    for p in sorted(files):
        joint.update(p.name.encode());joint.update(p.read_bytes())
    out=dict(primary_cells_by_domain=bydomain,compact_profile_cells=48,forward_time_cells=12,
             named_contenders=selected,authenticated_models=len(checked),files=len(files),
             joint_sha256=joint.hexdigest(),
             external_test_score_files_present={name:len(list((ART/name).glob("*/score-test-*.npz"))) for name in CORPORA[2:]})
    if any(out["external_test_score_files_present"].values()):
        raise ValueError("this is the prospective core freeze check")
    (RESULTS/"core-freeze.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out),flush=True)


if __name__=="__main__":main()
