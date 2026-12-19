"""Independent small-world checks. This file uses no retail data."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product

import numpy as np
from scipy import sparse

from evaluate import bounds_decision, shortlist
from grocery import sparse_peel
from recover import check_recovery, peel
from second import exclusive, peel_more, peel_two
from trades import cells


def as_rows(x):
    return [tuple(np.flatnonzero(row)) for row in x]


def restore(g, rows, remainder):
    merged = remainder.copy()
    for row in rows:
        y = np.zeros(len(g), dtype=int)
        y[list(row)] = 1
        merged += np.outer(y,y)
    assert np.all(remainder >= 0)
    assert np.array_equal(merged, g)


def check_small():
    x = np.asarray(list(product([0, 1], repeat=4)), dtype=np.int32)
    all_worlds = defaultdict(list)
    for ids in combinations_with_replacement(range(len(x)), 5):
        a = x[list(ids)]
        all_worlds[(a.T@a).tobytes()].append(as_rows(a))
    complete = missed = 0
    for key, worlds in all_worlds.items():
        g = np.frombuffer(key,dtype=np.int32).reshape((4,4))
        a, rows, rem = peel_more(g)
        restore(g, rows, rem)
        common = Counter(worlds[0])
        for candidate in worlds:
            check_recovery(candidate, rows)
            common &= Counter(candidate)
        common.pop((), None)
        if len(worlds)==1:
            complete += 1
        if common != Counter(rows):
            missed += 1
    print("worlds",sum(map(len,all_worlds.values())), "grams",len(all_worlds),
          "unique",complete,"missed_forced_rows",missed)
    assert 0<missed<len(all_worlds) and 0<complete<len(all_worlds)


def check_random():
    rng = np.random.default_rng(30291)
    for n in range(1, 21):
        for _ in range(20):
            x = (rng.random((n, 16)) < rng.uniform(.1,.9)).astype(np.int32)
            if n>3:
                x[-1] = x[0]
            g = x.T@x
            source = as_rows(x)
            a,rows,g1 = peel(g)
            b,more,g2 = sparse_peel(sparse.csr_matrix(g))
            assert a == b and Counter(rows)==Counter(more)
            assert np.array_equal(g1,g2.toarray())
            for decoder in [peel,peel_two,lambda g:peel_more(g,20)]:
                _, found, residue = decoder(g)
                check_recovery(source, found)
                restore(g, found, residue)
            for pivot in np.flatnonzero(g.diagonal()>=3):
                check_recovery(source, exclusive(g,pivot))
    left,right = cells((3,), (0,1,2))
    def gram(rows):
        data = np.array([[i in r for i in range(4)] for r in rows],dtype=int)
        return data.T@data
    assert np.array_equal(gram(left),gram(right))
    assert not peel_more(gram(left))[1]
    print("random designs",400,"and one ambiguous design")


def check_certificate():
    rng = np.random.default_rng(93657)
    for _ in range(200):
        low = rng.integers(-2,4,size=(1,7))
        high = low+rng.integers(0,3,size=(1,7))
        ranking = shortlist(low)
        worlds = np.where(np.array(list(product([0,1],repeat=7))), low, high)
        alt = shortlist(worlds)
        for k in [1,5]:
            bound, = bounds_decision(low,high,k,ranking)
            overlap = (ranking[:,:k,None] == alt[:,None,:k]).any(axis=-1).sum(axis=1)
            assert np.all(k-overlap <= bound)
    print("interval endpoint lists", 200*128)


if __name__ == "__main__":
    check_small()
    check_random()
    check_certificate()
