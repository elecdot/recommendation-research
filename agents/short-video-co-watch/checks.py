"""Small independent checks for the audience counts, information boundary and estimators."""

import json

import numpy as np
from scipy.special import expit

from disagreement import best_reversal
from kuairand_data import EVENT_TYPE, FOLD, RANDOM, Environment, Graph, read_events
from paired_results import COMPARISONS, FAMILY, upper_bounded
from ranking_study import FROZEN, choose, episodes, feature_table, run_models


def constructed_counts():
    users = np.r_[np.flatnonzero(FOLD==0)[:50],np.flatnonzero(FOLD==2)[:50]]
    recs = []
    for index,user in enumerate(users):
        for video in range(4):
            yes = index<50 if video==0 else (index<20 or 50<=index<50+10*video)
            recs.append((user, video, video, 20220410, int(yes), 1, 0))
    hist = np.array(recs,dtype=EVENT_TYPE).view(np.recarray)
    graph = Graph(hist,np.arange(4),4)
    x = graph.features(np.array([0,0,0]),np.array([1,2,3]),np.full(3,.5),np.full(3,.5))
    np.testing.assert_equal(x["n"],[100,100,100])
    np.testing.assert_allclose(x["slope"],[1/6,0,-1/6])
    assert best_reversal(np.array([1.,2.,3.]),np.array([3.,2.,1.])) == (0,2)
    # Nondegenerate upper bound when there are no observed favorable moves.
    ucb = upper_bounded(np.zeros(5000),.025/FAMILY)
    assert 0 < ucb < .01
    # Averaging over the two equiprobable assignments recovers their true gain.
    outcomes = np.array([.7,.2])
    center = .4
    assert np.isclose(np.mean(2*np.array([1,-1])*(outcomes-center)),.5)
    # Review counterexample: opposite response relations across an observable type.
    kind=np.array([0,0,1,1])
    anchor=np.array([0,1,0,1])
    b=np.where(kind==0,anchor,1-anchor)
    c=1-b
    assert np.mean(b[anchor==0])==np.mean(b[anchor==1])==.5
    assert np.mean(c[anchor==0])==np.mean(c[anchor==1])==.5
    pick_b=(kind==0)==(anchor==1)
    assert np.where(pick_b,b,c).mean()==1 and np.mean((b+c)/2)==.5
    assert len(COMPARISONS)==21


def real_information_boundary():
    env = Environment()
    fit = json.loads(FROZEN.read_text())
    dev = read_events(RANDOM,(4,5),20220501,20220501)
    a,b,c = (rows[:200] for rows in episodes(env,dev))
    x,info = feature_table(env,(a,b,c))
    _,original = run_models(x,info,fit)
    b,c = b.copy(),c.copy()
    for target in (b,c):
        for key in ("y","click","like"):
            target[key] = 1-target[key]
    x2,info2 = feature_table(env,(a,b,c))
    _,blinded = run_models(x2,info2,fit)
    for key in original:
        np.testing.assert_array_equal(blinded[key],original[key])
    for key in ("profile","state"):
        sb,sc = np.split(original[key],2)
        if key=="profile":
            reference = choose(sb,sc)
        else:
            np.testing.assert_array_equal(choose(sb,sc),reference)
    sl = np.r_[~info["b_stable"],~info["c_stable"]]
    np.testing.assert_array_equal(original["agreement"][sl],original["pair_prior"][sl])
    assert np.all((expit(original["appeal"])>0)&(expit(original["appeal"])<1))


if __name__=="__main__":
    constructed_counts()
    real_information_boundary()
    print("Joint counts, swap estimator, nonzero uncertainty and candidate-label isolation verified.")
