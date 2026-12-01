"""Regression checks for prospective time handling and a model-free packet decoder."""
import contextlib
import hashlib
import io
from pathlib import Path
import subprocess
import tempfile
from unittest.mock import patch

import numpy as np

import prepare
import snapshots
from run import ART, Layout, compile_replay
from prepare import DAY


def chronology(root):
    archive=root/"raw"
    archive.mkdir()
    (archive/"views").write_bytes(b"fixture")
    sid=np.array([1]*5+[2]*2)
    user=np.array([],dtype=np.int64)
    tm=np.array([1,2,3,3,4,1,2])
    it=np.array([7,8,9,10,11,12,13],dtype=np.uint32)
    with patch.object(prepare,"ART",root),patch.dict(prepare.SOURCES,{"fixture":("views","fixture")}), \
            patch.object(prepare,"read_events",return_value=(sid,user,tm,it)),contextlib.redirect_stdout(io.StringIO()):
        prepare.prepare("fixture")
    assert np.load(root/"fixture/item.npy").tolist()==[7,8,12,13]

    source=root/"sample"
    source.mkdir()
    cutoff=int(np.datetime64("2020-01-04","ms").astype(np.int64))
    train=[([cutoff-DAY+i*1000+j*10 for j in range(6)],
            [(i+j)%40 for j in range(6)]) for i in range(80)]
    queries=[([cutoff+10000+j*1000 for j in range(5)], [1,2,3,4,5]),
             ([cutoff+6*3600000-2,cutoff+6*3600000-1],[8,9])]
    def build(append_suffix):
        sessions=[(list(t),list(x)) for t,x in train+queries]
        if append_suffix:
            sessions[0][0].append(cutoff+3600000)
            sessions[0][1].append(1934)
            sessions[-1][0].append(cutoff+6*3600000+1)
            sessions[-1][1].append(1934)
        np.save(source/"time.npy",np.concatenate([s[0] for s in sessions]))
        np.save(source/"item.npy",np.concatenate([s[1] for s in sessions]).astype(np.uint32))
        np.save(source/"offsets.npy",np.r_[0,np.cumsum([len(s[0]) for s in sessions])])
        np.save(source/"user.npy",np.arange(len(sessions)))
        with patch.object(snapshots,"ART",root),patch.dict(snapshots.WINDOWS,{"sample":(3,1,6,[],[])}), \
                contextlib.redirect_stdout(io.StringIO()):
            snapshots.build("sample","2020-01-04")
        folder=root/"snapshots/sample-2020-01-04"
        with np.load(folder/"queries.npz") as q:
            data={k:q[k].tobytes() for k in q}
        return folder,{p.name:hashlib.sha256(p.read_bytes()).digest() for p in folder.glob("*.bin")},data
    folder,before,queries_before=build(False)
    _,after,queries_after=build(True)
    assert before==after and queries_before==queries_after
    return folder


def packets(root, model):
    exe=compile_replay()
    query=np.array([[7,11,5,1,2,3,4,5,5,1,2,3,4,5,5]],dtype="<u8")
    query.tofile(root/"queries")
    for kind in ["ids","local","branch","embedding","dictionary","conditional_embedding","flat_expanded","age_lists"]:
        for open_history in (False,True):
            c=Layout(kind,256,50,3,3,repeat=True,history_open=open_history)
            (root/"config").write_text(c.native()+"\n")
            subprocess.run([exe,"--packet",model,root/"config","1",root/"packet","shared"],check=True)
            assert (root/"packet").stat().st_size+20<=256
            subprocess.run([exe,model,root/"queries",root/"config",root/"out","shared","0","1"],check=True)
            outcomes=np.fromfile(root/"out",dtype=np.uint8).reshape(5,4)
            for age in range(4):
                hist=[str(i) for i in range(1,age+2)]
                ranked=list(map(int,subprocess.check_output([exe,"--decode",root/"packet",*hist]).split()))
                assert len(ranked)==len(set(ranked))<=10
                target=age+2
                rank=ranked.index(target)+1 if target in ranked else 0
                assert outcomes[age,0]==rank
                assert not rank or outcomes[age,1]
            subprocess.run([exe,model,root/"queries",root/"config",root/"out","shared","16","2"],check=True)


def two_click_factor_cache(root, model):
    """A packet fitted to two anchors must agree in a batch and in isolation."""
    exe=compile_replay()
    (root/"config").write_text(Layout("conditional_embedding",256,0,4,8).native()+"\n")
    def score(rows):
        np.asarray(rows,dtype="<u8").tofile(root/"queries")
        subprocess.run([exe,model,root/"queries",root/"config",root/"out","shared","0","2"],check=True)
        return np.fromfile(root/"out",dtype=np.uint8).reshape(-1,5,4)
    batches=[]
    for first in range(16):
        batches.append([[0,0,4,first,5,recent,target,target,target,1,2,3,4,4,4]
                        for recent in (first,4,6,9) for target in range(40)])
    expected=np.concatenate([score(x) for x in batches])
    assert np.array_equal(score(sum(batches,[])),expected), "factors reused across different candidate pools"


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as t:
        root=Path(t)
        model=chronology(root)
        packets(root,model)
        two_click_factor_cache(root,model)
    print("Prospective cutoffs and standalone packet round trips passed.")
