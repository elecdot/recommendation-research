"""Small exact implementation of the weighted rank procedure.

A design is a list of feature rows, target values, reference probabilities,
mass-zero directions and widths. The same rows are used in all markets.
Numbers can be integers or strings representing fractions or decimals.
No labels or private records enter the decoder. The combinatorial cost is
in the design stage. This reference implementation targets small alphabets.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from math import factorial, isqrt, prod
from pathlib import Path


def rational(x):
    return Q(str(x))


def powers(d, k):
    for level in range(k+1):
        for ids in combinations_with_replacement(range(d), level):
            yield tuple(ids.count(j) for j in range(d))


def put(p, a, x):
    if x:
        value = p.get(a, 0) + x
        if value:
            p[a] = value
        else:
            p.pop(a, None)


def plus(a, b):
    return tuple(i+j for i, j in zip(a, b, strict=True))


def times(p, q, degree):
    result = {}
    for a, x in p.items():
        room = degree-sum(a)
        for b, y in q.items():
            if sum(b)<=room:
                put(result, plus(a,b), x*y)
    return result


def unit_power(p, n, degree, d):
    """Formal integer power, including negative exponents, at constant 1."""
    zero = (0,)*d
    if p.get(zero)!=1:
        raise ValueError("expected a unit series")
    rem = {a:x for a,x in p.items() if a!=zero}
    term = {zero:Q(1)}
    out = term.copy()
    coef = 1
    for j in range(1, degree+1):
        term = times(term,rem,degree)
        coef = coef*(n-j+1)//j
        if not coef or not term:
            break
        for key,x in term.items():
            put(out,key,coef*x)
    return out


def multif(a):
    return prod(factorial(j) for j in a)


def eval_monomial(values, key):
    return prod(x**i for x,i in zip(values,key,strict=True) if i)


def evaluate(p, data):
    return sum((w*eval_monomial(data,key) for key,w in p.items()),Q(0))


def mgf(phi, law, degree):
    """Truncated generating function in t=log z."""
    result = {}
    for key in powers(len(phi[0]),degree):
        moment = sum(w*eval_monomial(x,key) for x,w in zip(phi,law,strict=True))
        put(result,key,moment/multif(key))
    return result


def products(d, gs, degree):
    """List nonzero g^alpha jets, retaining a zero jet for each linear term."""
    def visit(start, ids, value):
        for j in range(start,len(gs)):
            new = ids+(j,)
            p = times(value,gs[j],degree)
            if p or not ids:
                yield new,p
            if p and len(new)<degree and min(map(sum,p)) < degree:
                yield from visit(j,new,p)
    yield from visit(0,(),{(0,)*d: Q(1)})


@dataclass(frozen=True)
class Design:
    phi: tuple
    payoff: tuple
    base: tuple
    changes: tuple
    widths: tuple
    n: int
    markets: int
    order: int

    @classmethod
    def read(cls, data):
        def vector(row):
            return tuple(rational(x) for x in row)
        obj = cls(tuple(tuple(row) for row in data["features"]),
                  vector(data["payoff"]),vector(data["reference"]),
                  tuple(vector(v) for v in data["directions"]),vector(data["widths"]),
                  data["n"],data["markets"],data["order"])
        if not all(type(x) is int and x>=1 for x in (obj.n,obj.markets,obj.order)):
            raise ValueError("n, markets and order must be positive integers")
        if obj.order<2 or obj.n<obj.order:
            raise ValueError("choose n >= order >= 2")
        if not obj.phi or not obj.phi[0] or len(obj.phi)!=len(obj.payoff):
            raise ValueError("one nonempty feature row and one payoff per atom required")
        if any(len(row)!=len(obj.phi[0]) or any(type(x) is not int for x in row)
               for row in obj.phi):
            raise ValueError("features must form a rectangular integer array")
        if len(obj.base)!=len(obj.phi) or min(obj.base)<=0 or sum(obj.base)!=1:
            raise ValueError("positive reference probabilities must sum to one")
        if len(obj.widths)!=len(obj.changes) or any(h<0 for h in obj.widths):
            raise ValueError("one nonnegative width required per direction")
        basis = {}
        for v in obj.changes:
            if len(v)!=len(obj.base) or sum(v):
                raise ValueError("each direction must sum to zero across the atoms")
            row = {j:x for j,x in enumerate(v) if x}
            if insert(basis,row,Q(0))!="added":
                raise ValueError("directions must be linearly independent")
        return obj

    def expect(self, p):
        return sum(x*y for x,y in zip(self.payoff,p,strict=True))

    def prior_range(self):
        center = self.expect(self.base)
        width = sum(h*abs(self.expect(v)) for h,v in zip(self.widths,self.changes,strict=True))
        return (max(min(self.payoff),center-width),min(max(self.payoff),center+width))

    def project(self, coordinates):
        return tuple(tuple(row[i] for i in coordinates) for row in self.phi)


def insert(basis, row, rhs):
    """Add a linear constraint at its first nonzero coefficient."""
    row = row.copy()
    while row:
        key = min(row)
        if key not in basis:
            x = row[key]
            basis[key] = {a:v/x for a,v in row.items()}, rhs/x
            return "added"
        old,b = basis[key]
        coeff = row[key]
        for a,v in old.items():
            put(row,a,-coeff*v)
        rhs -= coeff*b
    return "inconsistent" if rhs else "redundant"


def solve(basis):
    result = {}
    for key in sorted(basis,reverse=True):
        row,rhs = basis[key]
        put(result,key,rhs-sum(v*result.get(a,0) for a,v in row.items()))
    return result


def rank_estimator(spec, noise_factor=Q(1)):
    """Returns the statistic as a polynomial in the released sums and R_K².

    The optional positive noise multiplier changes only the relative cost
    used to choose an estimator. At one we obtain the paper's R_K exactly.
    """
    noise_factor=rational(noise_factor)
    if noise_factor<=0:
        raise ValueError("positive multiplier required")
    k,n,d = spec.order,spec.n,len(spec.phi[0])
    f0 = mgf(spec.phi,spec.base,k)
    reciprocal = unit_power(f0,-1,k,d)
    gs = [times(mgf(spec.phi,v,k),reciprocal,k) if h else {}
          for v,h in zip(spec.changes,spec.widths,strict=True)]
    columns = []
    indices = set()
    for ids,p in products(d,gs,k):
        weight = n**(len(ids)-1)*prod(spec.widths[i] for i in ids)
        if not weight:
            continue
        target = spec.expect(spec.changes[ids[0]]) if len(ids)==1 else Q(0)
        columns.append((weight**2,p,target))
        indices.update(p)
    # All omitted coordinates are set to zero. Their profile columns vanish.
    for key in sorted(indices):
        weight2 = Q(n**sum(key),n*n*spec.markets)*noise_factor**2
        columns.append((weight2,{key:Q(1)},Q(0)))
    # Prefer coefficients of the lowest total degree during elimination.
    ordered = sorted(indices, key=lambda x:(sum(x),x))
    pos = {a:j for j,a in enumerate(ordered)}
    basis = {}
    r2 = Q(0)
    for w2,p,target in sorted(columns,key=lambda z:z[0],reverse=True):
        if insert(basis,{pos[a]:x for a,x in p.items()},target)=="inconsistent":
            r2=w2
            break
    lam = {ordered[i]:v for i,v in solve(basis).items()}
    center = spec.expect(spec.base)
    estimator = {}
    zero=(0,)*d
    put(estimator,zero,center)
    inv=unit_power(f0,-n,k,d)
    for beta,value in lam.items():
        for delta,c in inv.items():
            key = tuple(i-j for i,j in zip(beta,delta,strict=True))
            if min(key)>=0:
                put(estimator,key,value*c/(n*multif(key)))
    return estimator,r2


def expected_coefficients(spec, stat):
    """Return the exact polynomial in x for the expectation of stat(Y).

    Use only coordinates occurring in the statistic. Powers are reconstructed
    via the coefficients of the moment generating function of the table.
    """
    l = len(spec.widths)
    coords = [i for i in range(len(spec.phi[0])) if any(a[i] for a in stat)]
    zero = (0,)*l
    if not coords:
        return {zero:sum(stat.values(),Q(0))}
    d = len(coords)
    phi = spec.project(coords)
    w = {tuple(a[j] for j in coords):v*multif(a) for a,v in stat.items()}
    k = max(map(sum,w))
    f0 = mgf(phi,spec.base,k)
    inv = unit_power(f0,-1,k,d)
    gs = [times(mgf(phi,v,k),inv,k) if h else {}
          for v,h in zip(spec.changes,spec.widths,strict=True)]
    ref = unit_power(f0,spec.n,k,d)
    def test(series):
        return sum(v*series.get(a,0) for a,v in w.items())
    result = {}
    put(result,zero,test(ref))
    for ids,p in products(d,gs,k):
        if len(ids)>spec.n:
            continue
        alpha=tuple(ids.count(j) for j in range(l))
        coef=prod(spec.n-j for j in range(len(ids)))//multif(alpha)
        put(result,alpha,coef*test(times(ref,p,k)))
    return result


def envelope(spec, p):
    return sum((abs(c)*eval_monomial(spec.widths,a) for a,c in p.items()),Q(0))


def ceil_sqrt(x, places=12):
    scale = 10**places
    a = x.numerator*scale*scale
    v = isqrt(a//x.denominator)
    return Q(v + int(v*v*x.denominator < a),scale)


def certificate(spec, estimator):
    """Bound the archive-average bias and per-market centered second moment."""
    if any(len(a)!=len(spec.phi[0]) or any(type(j) is not int or j<0 for j in a)
           or sum(a)>spec.order for a in estimator):
        raise ValueError("expected nonnegative powers with total degree at most order")
    estimator={powers:rational(c) for powers,c in estimator.items()}
    bias = expected_coefficients(spec,estimator)
    put(bias,(0,)*len(spec.widths),-spec.expect(spec.base))
    for j,v in enumerate(spec.changes):
        put(bias,tuple(int(i==j) for i in range(len(spec.widths))),-spec.expect(v))
    offset = estimator.copy()
    put(offset,(0,)*len(spec.phi[0]),-spec.expect(spec.base))
    sq = times(offset,offset,2*spec.order)
    var = expected_coefficients(spec,sq)
    return envelope(spec,bias),envelope(spec,var)


def render(p):
    return [{"weight":str(v),"powers":list(a)} for a,v in sorted(p.items())]


def inspect(spec, counts=None, price=None, alpha=Q(1,20)):
    """Assumes feasible tables. Input checks cover multiplicity and scalar ranges only."""
    alpha=rational(alpha)
    if not 0<alpha<1:
        raise ValueError("alpha must be strictly between zero and one")
    poly,risk2 = rank_estimator(spec)
    bias,var = certificate(spec,poly)
    lo,hi = spec.prior_range()
    max_error = bias+ceil_sqrt(var/spec.markets)
    # Also offer the deterministic midpoint bound, chosen before any release.
    if (hi-lo)/2<max_error:
        poly = {(0,)*len(spec.phi[0]):(lo+hi)/2}
        bias=(hi-lo)/2
        var=Q(0)
        max_error=bias
    result={"rank_index_squared":str(risk2), "polynomial":render(poly),
            "uniform_bias_bound":str(bias), "one_table_variance_bound":str(var),
            "mean_absolute_error_bound":str(max_error),
            "prior_interval":[str(lo),str(hi)]}
    if counts is not None:
        total=0
        agg=Q(0)
        for entry in counts:
            y=entry["sums"]
            multiplicity=entry.get("count",1)
            if len(y)!=len(spec.phi[0]) or any(type(x) is not int for x in y):
                raise ValueError("a vector of integer feature sums is required")
            if type(multiplicity) is not int or multiplicity<1:
                raise ValueError("report multiplicities must be positive integers")
            for j,x in enumerate(y):
                col = [row[j] for row in spec.phi]
                if not spec.n*min(col)<=x<=spec.n*max(col):
                    raise ValueError("a sum is outside its coordinate range")
            total+=multiplicity
            agg+=multiplicity*evaluate(poly,y)
        if total!=spec.markets:
            raise ValueError("report count differs from number of markets")
        raw=agg/total
        point=max(lo,min(hi,raw))
        radius=bias+ceil_sqrt(var/(spec.markets*alpha))
        left=max(lo,point-radius)
        right=min(hi,point+radius)
        result.update(estimate=str(point), confidence_at_least=str(1-alpha),
                      interval=[str(left),str(right)])
        if price is not None:
            price=rational(price)
            decision="buy" if left>price else ("skip" if right<price else "unresolved")
            result.update(price=str(price),decision=decision,
                          estimated_net_gain=str(point-price))
    return result


if __name__ == "__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("input",type=Path)
    data=json.loads(cli.parse_args().input.read_text(),parse_float=str)
    print(json.dumps(inspect(Design.read(data), data.get("tables"), data.get("price"),
                             rational(data.get("alpha","1/20"))),
                     indent=2))
