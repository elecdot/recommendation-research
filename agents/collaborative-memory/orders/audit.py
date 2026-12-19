"""Exact finite-archive consequences of logged score conventions on the frozen policies."""
import argparse
import json
from pathlib import Path

import numpy as np

import moments as m
import study as s
from trades import interaction


def full_row_rank(a):
    """A full rank reduction modulo 1009 certifies full row rank over Q."""
    a = a.astype(np.int64).copy() % 1009
    for r in range(len(a)):
        c = np.flatnonzero(a[r])
        assert c.size
        col = c[0]
        pivot = pow(int(a[r, col]), -1, 1009)
        a[r] = (a[r] * pivot) % 1009
        a[r + 1:] = (a[r + 1:] - a[r + 1:, col, None] * a[r]) % 1009
    return len(a)


def width(n, gram):
    """The exact individual three-column Fréchet range from each 3 by 3 minor."""
    a, b, c = m.BLOCK.T
    x, y, z = gram[a,a], gram[b,b], gram[c,c]
    ab, ac, bc = gram[a,b], gram[a,c], gram[b,c]
    lo = np.maximum.reduce((np.zeros_like(x), ab+ac-x, ab+bc-y, ac+bc-z))
    hi = np.minimum.reduce((ab, ac, bc, n-x-y-z+ab+ac+bc))
    assert np.all(lo <= hi) and np.all(hi-lo <= n//4)
    return lo, hi


def atom_counts(n, gram, t):
    a,b,c = m.BLOCK.T
    x,y,z = gram[a,a], gram[b,b], gram[c,c]
    ab,ac,bc = gram[a,b], gram[a,c], gram[b,c]
    return np.column_stack((n-x-y-z+ab+ac+bc-t, z-ac-bc+t, y-ab-bc+t, bc-t,
                            x-ab-ac+t, ac-t, ab-t, t))


def bound_bits(active, n):
    """Explicit disjoint FOUR-person cubes, and a separate count per coordinate."""
    copies, left = divmod(n//4, active)
    lower = (copies + 2)**left * (copies + 1)**(active-left)
    return {"disjoint_lower_bits": (lower-1).bit_length(),
            "simple_upper_bits": active * (n//4).bit_length()}


def check_cubes():
    # Exhaust the effect of a trade on all 3150 columns for each of the 15
    # representative matchings on the first six items (relabel the six to extend).
    for edges in m.BLOCK[:15]:
        orders = []
        for atom in m.ATOM:
            row = []
            for e, sign in zip(edges, atom, strict=True):
                row.extend(m.pairs(10)[e][::int(sign)])
            orders.append(row + [6,7,8,9])
        x = m.signs(np.array(orders))
        assert np.array_equal(m.table(x[m.CROSS>0]), m.table(x[m.CROSS<0]))
        delta = m.private_count(x[m.CROSS>0])-m.private_count(x[m.CROSS<0])
        assert np.array_equal(delta, np.all(m.BLOCK == edges, axis=1).astype(int))
    print("Balanced four-ranking switches verified.")


def report(p,x):
    n = len(x)
    gram = m.table(x)
    counts = m.private_count(x)
    lo,hi = width(n,gram)
    alt = atom_counts(n, gram, lo)
    truth = atom_counts(n, gram, counts)
    assert np.all(alt>=0) and np.all(truth>=0) and np.all((lo<=counts)&(counts<=hi))
    assert np.array_equal(truth, np.stack([(s.encode(x)==i).sum(axis=0) for i in range(8)],axis=1))
    gamma = {}
    hits = {}
    zero = atom_counts(n, gram, np.zeros_like(counts))
    for name, action in p.items():
        table = s.hit_table(action)
        gamma[name] = interaction(action)
        slope = table @ m.CROSS
        assert np.array_equal(slope, 2*gamma[name].sum(axis=1))
        off = (zero*table).sum(axis=1)
        hits[name] = (truth*table).sum(axis=1)
        assert np.array_equal(hits[name], off + counts*slope)
        assert np.array_equal(hits[name], (alt*table).sum(axis=1) + (counts-lo)*slope)
    base = gamma["me6"]
    block = base.sum(axis=1) != 0
    separate = np.any(base != 0, axis=1)
    target = np.zeros((45,m.NB),int)
    for t in range(3):
        target[m.BLOCK[:,t],np.arange(m.NB)] = base[:,t]
    target=target[np.any(target,axis=1)]
    assert full_row_rank(target)==33
    ret = dict(blocks=m.NB, base_block=int(block.sum()), base_separate=int(separate.sum()),
               base_target=len(target), n=n, widths=dict(min=int((hi-lo).min()),max=int((hi-lo).max())))
    for name in ("full","projected"):
        change = (p[name]!=p["me6"]).any(axis=(1,2))
        need = (gamma[name]-base).sum(axis=1) != 0
        nb = int(need.sum())
        # Independence from the 45 reported target totals and the single total.
        assert full_row_rank(target[:,~need])==len(target)
        assert np.array_equal(change,need)
        val = hits[name]-hits["me6"]
        known = (hits["me6"]-(atom_counts(n,gram,lo)*s.hit_table(p["me6"])).sum(axis=1))
        residual = np.zeros(m.NB,dtype=np.int64)
        residual[block] = known[block]//(2*base.sum(axis=1)[block])
        residual[need&~block] = (counts-lo)[need&~block]
        rebuilt = atom_counts(n, gram, residual+lo)
        assert ((rebuilt*(s.hit_table(p[name])-s.hit_table(p["me6"]))).sum(axis=1)==val).all()
        ret[name] = dict(
            changed_cells=int((p[name]!=p["me6"]).sum()), active=nb,
            base_target_alone=nb, block_missing=int((need & ~block).sum()),
            separate_missing=int((need & ~separate).sum()),
            observed_bit_upper=int(sum(int(v).bit_length() for v in (hi-lo)[need])),
            block_bit_upper=int(sum(int(v).bit_length() for v in (hi-lo)[need & ~block])),
            separate_bit_upper=int(sum(int(v).bit_length() for v in (hi-lo)[need & ~separate])),
            **bound_bits(nb,n)
        )
    return ret


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--private", type=Path, default=s.ROOT / "fitted")
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    check_cubes()
    policies, _ = s.resume("gate", args.private, Path(__file__).parent)
    result = report(policies, s.cohort("E"))
    print(result)
    if args.out:
        args.out.write_text(json.dumps(result, indent=2) + "\n")
