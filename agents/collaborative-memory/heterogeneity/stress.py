"""Synthetic covariance cancellation and a semi-synthetic Jester audit.

All estimators except the two raw comparators operate on first and second
moments only. Resampling is for a controlled design test, not a new holdout.
"""
import argparse
import csv
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"aggregation"))
from transfer import hist, me, panel, space, training, utilities, ROOT  # noqa: E402


SEED = 1843769
MARKETS = 256


def transform(d):
    signs = 2*space(d)-1
    items = [(j,) for j in range(d)] + list(combinations(range(d),2))
    phi = np.array([signs[:, t].prod(axis=1) for t in items]).T
    return signs, items, phi


def witnesses(n, orientation):
    """Exactly the same first two moments of the normalized *table* for ± signs."""
    signs, labels, phi = transform(3)
    f = signs.prod(axis=1)
    gamma = .25
    p = []
    for triple in product([-1, 1], repeat=3):
        # Phi columns are (1,2,3,12,13,23).
        z = np.r_[triple, -orientation*np.array(triple)[::-1]]
        mu = np.sqrt(gamma/(n-1))*z
        p.append((1 + orientation*gamma*f + phi @ mu)/8)
    p = np.asarray(p)
    assert p.min() > 0
    u = p @ phi
    # Second moment of the sum divided by sqrt(n).
    np.testing.assert_allclose(u.mean(axis=0), 0, atol=1e-12)
    np.testing.assert_allclose((phi.T*p.mean(axis=0))@phi +
                               (n-1)*u.T@u/len(u), (1+gamma)*np.eye(6), atol=1e-12)
    return p, phi, f, labels, signs


def survey(homogeneous=False):
    """Uniform mixture of empirical laws, optional refilling from the pooled law."""
    source, dev = training()
    source = source[:, 1:-1]
    x = [dev[:, 1:-1], panel(2)[:, 1:-1], panel(3)[:, 1:-1],
         (np.load(ROOT / "later-3.npy") > 0).astype(float)]
    p = np.array([hist(y) for y in x])
    if homogeneous:
        p = p.mean(axis=0, keepdims=True)
    f = utilities(hist(source), 2) - utilities(me(source), 2)
    signs, labels, phi = transform(8)
    return p, phi, f, labels, signs


def payoff(phi, labels, x, f):
    """Walsh expansion. Average equally over the three ways to realize each triple."""
    beta = phi.T @ f / len(f)
    weights = np.zeros((len(labels),len(labels)))
    for s in combinations(range(x.shape[1]), 3):
        a = x[:, s].prod(axis=1) @ f / len(f)
        if abs(a) < 1e-14:
            continue
        for i in s:
            col = labels.index(tuple(j for j in s if j != i))
            weights[i,col] += a/6
            weights[col,i] += a/6
    value = f.mean() + phi@beta + ((phi@weights)*phi).sum(axis=1)
    np.testing.assert_allclose(value,f,atol=1e-13)
    return f.mean(), beta, weights


def estimate(s, t, u, n, intercept, beta, mat):
    """Two and three half-size count bundles. No hidden probabilities passed in."""
    # Each argument is a table mean. Half-batches s and t are linked.
    total = (s+t)/2

    def cross(a,b):
        return np.sum((a@mat)*b, axis=-1)

    def rule(a):
        return intercept + a@beta

    base = rule(total).mean(axis=1)
    prod = cross(total,total)
    mean = total.mean(axis=1)
    cov = cross(total-mean[:,None,:],total-mean[:,None,:]).sum(axis=1)/(len(total[0])-1)
    pooled = base + prod.mean(axis=1) + (n-1)*cov
    linked = base + (cross(s,t) + n/4*cross(s-t,s-t)).mean(axis=1)
    # Market sizes n/2 and 3n/2, balanced *number* of markets and same overall rows.
    short = s[:, :MARKETS//2]
    long = ((s+t+u)/3)[:, MARKETS//2:]
    x, y = 2/n, 2/(3*n)
    first = (1-y)/(x-y)
    unlinked = ((rule(short).mean(axis=1)+rule(long).mean(axis=1))/2
                + first*cross(short,short).mean(axis=1)
                + (1-first)*cross(long,long).mean(axis=1))
    return {"homogeneous_formula": pooled, "two_sizes": unlinked, "linked": linked}


def generate(design, n, repeats, market_law):
    p,phi,f,labels,signs = market_law
    constant, beta, mat = payoff(phi,labels,signs,f)
    np.testing.assert_allclose(p.sum(axis=1), 1., atol=1e-12)
    truth = float(p.mean(axis=0) @ f)
    mu = p@phi
    diff = mu-mu.mean(axis=0)
    expected = truth + (n-1) * float(((diff @ mat)*diff).sum(axis=1).mean())
    # Well-defined since the two market cohorts have the same exogenous law.
    rng = np.random.default_rng([SEED,n,design])
    groups = {}
    shape = (8, MARKETS)
    assert repeats%shape[0] == 0
    for _ in range(repeats//shape[0]):
        env = rng.integers(len(p), size=shape)

        def batch():
            counts = np.empty((*shape,len(f)))
            for i, law in enumerate(p):
                mask = env == i
                counts[mask] = rng.multinomial(n//2, law, int(mask.sum()))
            return counts/(n//2)

        a,b,c = batch(),batch(),batch()
        outs = estimate(a@phi,b@phi,c@phi,n,constant,beta,mat)
        outs["all_rows"] = (((a+b)@f)/2).mean(axis=1)
        observed = np.zeros(shape)
        for i,law in enumerate(p):
            mask = env == i
            observed[mask] = rng.choice(f, size=int(mask.sum()), p=law)
        outs["one_row"] = observed.mean(axis=1)
        for name,sample in outs.items():
            groups.setdefault(name,[]).append(sample)
    for name,chunks in groups.items():
        values = np.concatenate(chunks)
        predicted = expected if name=="homogeneous_formula" else truth
        se = values.std(ddof=1)/np.sqrt(repeats)
        if abs(values.mean()-predicted) > 6*se+1e-11:
            raise AssertionError((design,n,name,values.mean(),predicted,se))
        yield dict(case=["positive","negative","survey","pooled_survey"][design],
                   n=n,markets=MARKETS,repeats=repeats,method=name,target=truth,
                   expectation=predicted,estimate=values.mean(),monte_carlo_se=se,
                   sd=values.std(ddof=1),unclipped_mae=np.abs(values-truth).mean(),
                   wrong_sign=np.mean((values*truth<0)+.5*(values==0)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=Path("stress.csv"))
    parser.add_argument("--repeats", type=int, default=512)
    parser.add_argument("--synthetic-only", action="store_true")
    args = parser.parse_args()
    rows = []
    for n in [32,128,512]:
        cases = [witnesses(n,1), witnesses(n,-1)]
        if not args.synthetic_only:
            cases += [survey(),survey(True)]
        for design, setup in enumerate(cases):
            rows.extend(generate(design,n,args.repeats,setup))
    with args.out.open("w",newline="") as handle:
        wr = csv.DictWriter(handle,fieldnames=list(rows[0]),lineterminator="\n")
        wr.writeheader()
        for row in rows:
            wr.writerow({k:f"{v:.11g}" if isinstance(v,float) else v for k,v in row.items()})
