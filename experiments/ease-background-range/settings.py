"""Recover an old training bank and just the requested split, with its archived identities."""
import numpy as np
from scipy import sparse
from workspace import CACHE, DATA, OLD, OLD_CACHE, REAL, digest, read, read_json
from chain_stability import CHAINS, EXTRA
from evaluation_null import cohort_margins, make_fold
from nulls import SEEDS
from pure_null import seeds
from ranking import Scorer, load_fold, validation_cohorts


def old_folder(setting):
    return OLD/"results"/dict(zip(REAL,("","matched-yelp","matched-yelp-second"))).get(setting,"pure-null")


def old_rows(setting,typ):
    p=old_folder(setting)
    name="selection" if typ=="grid" and setting=="yelp-pilot" else typ
    rows=read(p/f"{name}.csv")
    return rows if setting in REAL else [v for v in rows if int(v["world"])==int(setting[-3:])]


def load_model(setting):
    if setting in REAL:
        sc=Scorer()
        if setting==REAL[0]:
            paths=[OLD_CACHE/f"null-{s}.npz" for s in SEEDS]
        else:
            ids=CHAINS if setting==REAL[1] else EXTRA
            paths=[OLD_CACHE/"chain-length"/f"{s}-128.npz" for s in ids]
        old=read_json(old_folder(setting)/"run.json")
        expected=old.get("scale",old.get("degree_scale"))
    else:
        world=int(setting[-3:]); root=CACHE/setting
        lock=read_json(root/"bank-lock.json")
        assert lock["world"]==world and len(lock["fits"])==5
        for fit in lock["fits"]:
            for name, h in fit["files"].items():assert digest(root/name)==h
        sc=Scorer(sparse.load_npz(root/"train.npz"),sparse.load_npz(root/"bank.npz"))
        paths=[root/f"ref-{i}.npz" for i in range(1,5)]
        expected=float(old_rows(setting,"runs")[0]["scale"])
    tables=[]
    for path in paths:
        with np.load(path) as f:
            np.testing.assert_array_equal(f["degree"],sc.degree)
            tables.append(f["mean"])
    table=np.mean(tables,axis=0);scale=sc.scale(table)
    np.testing.assert_allclose(scale,expected,atol=1e-7,rtol=1e-6)
    return sc,table,scale


def fold_for(setting,which):
    assert which in ("screen","assessment")
    # The historic val files contain both cohorts; only selected rows enter this fold.
    fold=load_fold(DATA,"val",1024) if which=="screen" else validation_cohorts()[1]
    if setting in REAL:return fold
    idx=5 if which=="screen" else 6
    fold,meta=make_fold(cohort_margins(fold),seeds(int(setting[-3:]),idx,3),128)
    rec=next(r for r in old_rows(setting,"cohorts") if r["cohort"]==which)
    for k,v in meta.items():assert str(v)==rec[k]
    return fold
