"""Verify the prospective registration of inventory, cloud-prior and source challenges."""

from hashlib import sha256
import json

from data import ART,CORPORA,FROZEN,SEEDS,model_dir
from inference import EXTERNAL
from nominate import digest
from records import RESULTS


def main():
    paths=[];checks=0
    for name in EXTERNAL:
        for depth in (1,3):
            for seed in SEEDS:
                for rate in (24,48):
                    parent=FROZEN/f"{name}-L{depth}-s{seed}-{rate}.json"
                    source=json.loads(parent.read_text())
                    for kind in ("catalog","inventory1024","cloud"):
                        path=FROZEN/f"{kind}-{name}-L{depth}-s{seed}-{rate}.json";rec=json.loads(path.read_text())
                        assert rec["parent"]==digest(parent)
                        if kind=="cloud":
                            assert rec["cloud_only_bytes"]==1040
                            for tag in rec["choices"].values():
                                assert rec["methods"][tag]["hash"]==source["methods"][tag]["hash"]
                        else:
                            for choice,c in rec["choices"].items():
                                assert source["methods"][c["tag"]]["hash"]==c["hash"]
                                assert c["bytes"]==rec["cap"] if choice.endswith("-exact") else c["bytes"]<=rec["cap"]
                        paths.append(path);checks+=len(rec["choices"])
        for seed in SEEDS:
            path=FROZEN/f"catalog-pq-{name}-s{seed}.json";rec=json.loads(path.read_text())
            assert rec["parent"]==digest(FROZEN/f"catalog-{name}-L1-s{seed}-48.json")
            for v in rec["choices"].values():
                assert digest(model_dir(name,1,seed)/v["file"])==v["hash"]
            paths.append(path);checks+=len(rec["choices"])
    for name in CORPORA:
        for dim in (32,96):
            path=FROZEN/f"reference-{name}-L2-d{dim}-s2020.json";rec=json.loads(path.read_text())
            folder=model_dir(name,2,2020,dim);trained=rec["trained"]
            assert trained==json.loads((folder/"published.json").read_text())
            for role,src in (("native","native"),("pooled","fused"),("pooled_best","fused-best")):
                assert digest(folder/f"published-{src}.npz")==trained[role+"_hash"]
            paths.append(path);checks+=len(rec["choices"])
    forbidden=("*/L*/catalog-reselected-*.npz","*/L*/inventory1024-reselected-*.npz","*/L*/catalog-pq-test.npz",
               "*/L*/cloud-order-*.npz","*/L2*/published-test.npz")
    outcomes=sum(len(list(ART.glob(g))) for g in forbidden)
    assert outcomes==0 and len(paths)==86
    h=sha256()
    for p in sorted(paths):h.update(p.name.encode());h.update(p.read_bytes())
    report=dict(files=len(paths),checked_choices=checks,outcome_files_before_registration=outcomes,joint_sha256=h.hexdigest())
    (RESULTS/"inventory-reference-seal.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)


if __name__=="__main__":main()
