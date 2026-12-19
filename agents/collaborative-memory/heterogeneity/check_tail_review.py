"""Independent exact checks for two-counter certificates.

No survey data or other project modules. Use the standard Python interpreter
with assertions enabled in the locked root environment. The original 15
design points and the common-threshold variant are both checked.
"""
import csv
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement, product
from math import ceil, comb, factorial, log1p, prod, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
DESIGN = ((101, Q(1, 20), 19), (321, Q(1, 20), 32), (811, Q(1, 30), 46))
BUDGETS = (64, 128, 256, 512, 1024)
SIGNS = tuple(product((-1, 1), repeat=3))


def psi(x):
    return x + tuple(prod(x)*v for v in x)


def row_laws(n, d, side):
    # The less frequent parity class upweights one of its four possible
    # profiles. Its other three share the same smaller probability.
    t = (n-1)*d*d
    assert (1-t)/2 > d
    laws = []
    for z in SIGNS:
        if prod(z) != -side:
            continue
        W = []
        for x in SIGNS:
            p = (1+side*t*prod(x))/8
            y = psi(x)
            if prod(x) == -side:
                p += (3 if x == z else -1)*d/4
            assert p > 0
            assert p == (1+side*t*prod(x)+d*sum(
                       (y[i]-side*y[3+i])*z[i] for i in range(3)))/8
            W.append(p)
        assert sum(W) == 1
        assert sum(p*prod(x) for p, x in zip(W, SIGNS)) == side*t
        laws.append(tuple(W))
    for i in range(6):
        partial = [sum(w*psi(x)[i] for w, x in zip(law, SIGNS)) for law in laws]
        assert sorted(partial) == [-d, -d, d, d]
    return laws


def covariance_matrix(n, d, side):
    # Recover raw mixed moments by polarization of scalar moments.
    laws = row_laws(n, d, side)

    @cache
    def m(k, ids):
        if not ids:
            return Q(0)
        val = Q(0)
        w = [sum(psi(x)[i] for i in ids) for x in SIGNS]
        for law in laws:
            q = [sum(a*z**j for a,z in zip(law, w)) for j in range(1, k+1)]
            # Recursively convolve iid blocks by adding two independent sums.
            @cache
            def moment(L, r):
                if not r:
                    return Q(1)
                if L == 1:
                    return q[r-1]
                return sum(comb(r,j)*moment(L//2,j)*moment(L-L//2,r-j)
                           for j in range(r+1))
            val += moment(n,k)
        return val/4

    @cache
    def mixed(ids):
        k = len(ids)
        dif = Q(0)
        for bits in product((0, 1), repeat=k):
            sub = tuple(i for i,y in zip(ids,bits) if y)
            dif += (-1)**(k-len(sub))*m(k,sub)
        return dif/factorial(k)

    polys = [f for k in (1,2) for f in combinations_with_replacement(range(6),k)]
    for f in polys:
        assert mixed(f) == (n*(1+(n-1)*d*d) if len(f)==2 and f[0]==f[1] else 0)
    return [[mixed(tuple(sorted(x+y))) - mixed(x)*mixed(y) for y in polys]
            for x in polys]


def determinant(a):
    # LDL decomposition without pivoting. Every pivot must be positive.
    a = [list(x) for x in a]
    val = Q(1)
    for j in range(len(a)):
        assert a[j][j] > 0
        val *= a[j][j]
        for i in range(j+1, len(a)):
            w = a[i][j]/a[j][j]
            for k in range(j+1, len(a)):
                a[i][k] -= w*a[j][k]
    return val


def affinity(n, d):
    A,B = (covariance_matrix(n,d,k) for k in (1,-1))
    M = [[(x+y)/2 for x,y in zip(a,b)] for a,b in zip(A,B)]
    u,v = determinant(A), determinant(B)
    assert u == v
    return u/determinant(M)


@cache
def simplex(n, k):
    # Dynamic programming for the balanced integer masses at each H.
    ways = [1]
    q = []
    for j in range(n+1):
        assert sum(ways) == 2**j
        q.append(sum(w for i,w in enumerate(ways) if abs(2*i-j)>=k) << (n-j))
        ways = [x+y for x,y in zip([0]+ways,ways+[0])]
    # Enumerate every feasible two-point support at EH=n/2. Find a
    # matching affine minorant to certify the LP on all n+1 grid points.
    assert n%2 == 1
    m = n//2
    bestL,bestR = 2**(n+1),1
    best = None
    for i in range(m+1):
        for j in range(m+1,n+1):
            a,b = (2*j-n)*q[i]+(n-2*i)*q[j], 2*(j-i)
            if a*bestR < b*bestL:
                bestL,bestR = a,b
                best = i,j
    i,j = best
    assert q[j]>=q[i]
    assert all((x-i)*(q[j]-q[i]) <= (z-q[i])*(j-i) for x,z in enumerate(q))
    return Q(bestL,bestR << n),i,j,q


@cache
def trinomial(n, growth, shift):
    # Build the entire ternary law by n shifts and additions.
    den = 2*growth.denominator*shift.denominator
    a,b,c = int((growth-shift)*den/2),int((1-growth)*den),int((growth+shift)*den/2)
    assert min(a,b,c) >= 0 and a+b+c==den
    z=[1]
    for _ in range(n):
        z=[a*l+b*m+c*h for l,m,h in zip(z+[0,0],[0]+z+[0],[0,0]+z)]
    assert sum(z)==den**n
    return z,den**n


def tail(n, growth, shift, threshold):
    v,d = trinomial(n,growth,shift)
    return Q(sum(w for i,w in enumerate(v) if abs(i-n)>=threshold),d)


def cdf(n,p,k):
    if k<0:
        return Q(0)
    a,b=p.numerator,p.denominator-p.numerator
    return Q(sum(comb(n,i)*a**i*b**(n-i) for i in range(k+1)),p.denominator**n)


def envelope(n,p,k):
    unit = 10**36
    l = int(unit*p)
    lo,hi = Q(l,unit),min(Q(1),Q(l+1,unit))
    return cdf(n,hi,k),cdf(n,lo,k)


def check_test(n,d,k,B):
    t = (n-1)*d*d
    r=(1-t)/2
    p,i,j,_ = simplex(n,k)
    win = tail(n,r,d,k)
    opp = tail(n,1-r,Q(0),k)
    crit=-1
    while True:
        lo,hi=envelope(B,p,crit+1)
        if lo>Q(1,40):
            break
        assert hi<=Q(1,40)
        crit+=1
    size = envelope(B,p,crit)[1]
    mine = envelope(B,win,crit)[0]
    theirs = envelope(B,opp,crit)[1]
    assert size <= Q(1,40) and theirs <= Q(1,40)
    lower=max(Q(0),mine-theirs)
    if n==811 and B==512:
        assert lower>Q("0.99203365")
    print("n, k, support, B, cutoff, p, size, power",
          n,k,(i,j),B,crit,*[format(float(z),".12g") for z in (p,size,lower)])
    return dict(cutoff=crit,null_lower=p,true_tail=win,opposite_tail=opp,
                one_direction_size_upper=size,correct_event=mine,wrong_event=theirs,
                correct_event_lower=mine,wrong_event_upper=theirs,
                resolved_correct_lower=lower)


def balanced():
    # Conditional tails at asymmetric win probabilities, computed by summation.
    for h in range(0,31):
        for k in range(1,h+2):
            values = [sum(comb(h,j)*q**j*(40-q)**(h-j)
                          for j in range(h+1) if abs(2*j-h)>=k) for q in range(20,41)]
            assert values==sorted(values)


def main():
    balanced()
    table = {}
    for n,d,k in DESIGN:
        for B in BUDGETS:
            t=ceil(max(1.6, log1p(min(n,B))**.25)*sqrt(n))
            for threshold in sorted({k,t}):
                table[n,threshold,B]=check_test(n,d,threshold,B)
    with (HERE/"tail.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    for line in rows:
        key = tuple(int(line[k]) for k in ("n","threshold","B"))
        got=table[key]
        for col,x in got.items():
            if col in line:
                assert abs(Q(line[col])-x) < Q(1,10**12)*max(abs(x),Q(1,10**32)), (key,col,x)
    print("All",len(rows),"finite rows checked")
    with (HERE/"tail-loss.csv").open() as stream:
        for row in csv.DictReader(stream):
            n,d = int(row["n"]),Q(row["d"])
            z = affinity(n,d)
            p = Q(row["gaussian_error_lower"])
            assert z==Q(row["affinity_squared"])
            assert 4*p*(1-p)<=z and 0<p<Q(1,2)
            # Square both sides to check the second bound without floating error.
            scale = Q(comb(12,6),2**13)
            b = Q(int(10**8*float(scale)*sqrt(float(z))),10**8)
            assert b*b<=z*scale*scale<(b+Q(1,10**8))**2
            print("n, affinity squared, error floors", n, float(z), float(p), float(b))


if __name__ == "__main__":
    main()
