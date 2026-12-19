"""Rank witnesses for gains of the five frozen policies and random mixtures."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ORDERS = Path(__file__).resolve().parents[1] / "orders"
sys.path.insert(0,str(ORDERS))

import curve
import moments
import study


def compute(p):
    methods = study.LISTS
    matrices = np.array([study.hit_table(p[k]) - study.hit_table(p["me6"]) for k in methods])
    cubic = matrices @ moments.CROSS
    assert curve.mod_rank(cubic) == len(methods)
    keep = np.any(matrices != 0,axis=(0,2))
    blocks = moments.BLOCK[keep]
    tables = matrices[:,keep,:]

    def gains(orders):
        a,b,c = blocks.T
        x = (moments.signs(orders) > 0).astype(np.uint8)
        code = 4*x[:,a] + 2*x[:,b] + x[:,c]
        return np.column_stack([tab[np.arange(len(a)),code].sum(axis=1) for tab in tables])

    rng = np.random.default_rng(316020)
    count = 1024
    ids = rng.integers(0,3628800,count)
    patterns = np.array(curve.PATTERNS)[rng.integers(0,len(curve.PATTERNS),count)]
    a = curve.cubes(curve.unrank(ids),patterns,gains).reshape(count,16,len(methods))
    assert not np.einsum("t,ntj->nj",curve.COEFF,a).any()
    i,j = np.triu_indices(len(methods))
    matrix = np.einsum("t,ntj->nj",curve.COEFF,a[:,:,i]*a[:,:,j])
    rank = curve.mod_rank(matrix)
    singles = curve.mod_rank(matrix[:,i==j])
    assert rank==15 and singles==5
    return dict(queries=methods, support_permutations=3628800, synthetic_cubes=count,
                policy_rank=curve.mod_rank(cubic), square_rank=singles, product_rank=rank,
                modulus=1009, seed=316020)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--private",type=Path, default=study.ROOT/"fitted")
    cli.add_argument("--out",type=Path)
    args = cli.parse_args()
    p,_ = study.resume("gate",args.private,ORDERS)
    result=compute(p)
    print(result)
    if args.out:
        args.out.write_text(json.dumps(result,indent=2)+"\n")
