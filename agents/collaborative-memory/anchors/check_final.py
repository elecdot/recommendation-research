"""Independent finite checks for the common-rate review. No external inputs.

Run from the root uv project, with Python's assertions enabled. All arithmetic
is integer or rational. These checks test identities, not asymptotic convergence.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache, reduce
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod
from operator import xor


def falling(j, r):
    return prod(j-k for k in range(r))


def star_operators():
    """Expand every monomial for small d, including repeated variables."""
    cases = terms = 0
    for d, minimum in product(range(1, 6), (1, 2)):
        m = d//minimum
        if not m:
            continue
        factors = [tuple(i for i in range(d) if mask >> i & 1)
                   for mask in range(1 << d)
                   if mask == 0 or mask.bit_count() >= minimum]
        t = tuple(range(2, d+2))
        theta = {a:(sum(a)+1)*(-1)**len(a) for a in factors}
        tA = lambda a: prod(t[i] for i in a)
        F = sum(theta[a]*tA(a) for a in factors)
        n = 17
        mean = Q(2*n, 5)
        q = lambda j: ((Q(j)-mean)/(1-mean))**(m-1)
        c = [sum((-1)**(r-i)*comb(r, i)*q(i+1) for i in range(r+1))
             /factorial(r) for r in range(m)]
        assert c[0] == 1
        for j in range(n+1):
            assert sum(x*falling(j-1, r) for r, x in enumerate(c)) == q(j)
        for ell in range(1, m+1):
            split = 0
            for old in product(factors, repeat=ell-1):
                degree = [1+sum(i in a for a in old) for i in range(d)]
                labels = [[] for _ in range(ell)]
                turn = 0
                for i, power in enumerate(degree):
                    for _ in range(power):
                        labels[turn % ell].append(i)
                        turn += 1
                assert all(tuple(a) in theta and len(a) >= minimum for a in labels)
                if minimum == 2 and d%2:
                    assert max(map(len, labels)) >= 3
                split += prod(theta[a] for a in old)*prod(tA(a) for a in labels)
                terms += 1
            assert split == prod(t)*F**(ell-1)
            for j in range(1, n+1):
                lhs = falling(j, ell)*F**(j-ell)*split if j >= ell else 0
                assert lhs == falling(j-1, ell-1)*j*F**(j-1)*prod(t)
                cases += 1
    return terms, cases


def convolve(left, right):
    out = Counter()
    for (a,b,c,w), u in left.items():
        for (h,i,j,z), v in right.items():
            out[a+h,b+i,c+j,w+z] += u*v
    return out


def two_windows():
    """Interpolate using central counts, against exact conditional convolutions."""
    n = 10
    signs = list(product((-1,1), repeat=3))
    v, w = {}, {}
    truth = Q(0)
    for ix, weight in enumerate((Q(1,3), Q(2,3))):
        plus = {k:1+(i+ix)**2 % 9 for i, k in enumerate(signs)}
        minus = {k:1+(i+2*ix)**3 % 7 for i, k in enumerate(signs)}
        def rows(p, pos):
            law = Counter()
            for (a,b,c), u in p.items():
                label = (a,0,0,b*c) if pos else (0,b,c,b*c)
                law[label] += u
            return law
        x, y = rows(plus, True), rows(minus, False)
        truth += weight*Q(sum(prod(k)*u for k,u in plus.items()), sum(plus.values()))
        for j in range(1,n):
            dist = {(0,0,0,0):1}
            for i in range(n):
                dist = convolve(dist, x if i < j else y)
            denom = sum(dist.values())*j
            v[j] = v.get(j,0)+weight*Q(sum(a*z*u for (a,b,c,z),u in dist.items()), denom)
            w[j] = w.get(j,0)+weight*Q(sum(a*b*c*u for (a,b,c,z),u in dist.items()),
                                         denom*(n-j))
    def line(vals, j):
        return ((6-j)*vals[4]+(j-4)*vals[6])/2
    for vals in (v,w):
        assert all(line(vals,j) == x for j,x in vals.items())
    assert line(v,1)-(n-1)*line(w,n-1) == truth
    return truth


def jet_orders(d, limit, mu=0):
    """Direct high-temperature jets at a fixed pivot sign mean mu.

    The pivot is 1. A monomial in its tilt variable costs one unit. Every
    other tilt variable costs two. The leading pivot of a target after
    eliminating every product with at least two factors gives the order.
    """
    edges = [i for i in range(1, 2 << d) if i.bit_count() <= 2]
    mass = lambda key: 2*len(key)-key.count(1)
    def put(p, key, v):
        if not v:
            return
        p[key] = p.get(key,0)+v
        if not p[key]:
            del p[key]
    def times(p, r, cap):
        out = {}
        for a,x in p.items():
            room = cap-mass(a)
            for b,y in r.items():
                if mass(b) <= room:
                    put(out, tuple(sorted(a+b)), x*y)
        return out
    h = [{} for _ in range(2 << d)]
    for s in range(1, (limit+1)//2+1):
        for e in combinations(edges,s):
            if mass(e) <= limit:
                h[reduce(xor,e)][e] = 1
    # Clear the denominators of all generator columns at once. This
    # multiplies the series by the same unit F**(limit//2), preserving
    # first nonzero weighted order after any linear combination.
    mu = Q(mu)
    F = {():mu.denominator, **{key:mu.denominator for key in h[0]}}
    if mu:
        F.update({key:mu.numerator for key in h[1]})
    g = {i:h[i] for i in range(2, 2 << d)}
    minimum = {i:min(map(mass,p),default=limit+1) for i,p in g.items()}
    def column(ids):
        room = limit-sum(minimum[i] for i in ids)
        p = {():1}
        for i in ids:
            room += minimum[i]
            p = times(p,g[i],room)
        for _ in range(limit//2-len(ids)):
            p = times(p,F,limit)
        return p
    def test(target):
        basis = {}
        def insert(p):
            row = p.copy()
            while row:
                k = min(row, key=lambda u:(mass(u),u))
                if k not in basis:
                    basis[k] = row
                    return mass(k)
                b = basis[k]
                scale = Q(row[k],b[k])
                for c,x in b.items():
                    put(row,c,-x*scale)
            return None
        for s in range(2,limit//2+1):
            for ids in combinations_with_replacement(g,s):
                if (reduce(xor,ids)^target) > bool(mu) or sum(minimum[x] for x in ids) > limit:
                    continue
                insert(column(ids))
        if mu:
            insert(column((target^1,)))
        return insert(column((target,)))
    return tuple(test(i) for i in ((2 << d)-2,(2 << d)-1))


def matchings(vertices):
    if not vertices:
        yield ()
        return
    a = vertices[0]
    for i,b in enumerate(vertices[1:],start=1):
        for tail in matchings(vertices[1:i]+vertices[i+1:]):
            yield (a|b,)+tail


def four_test(n):
    """Compute E_p V_a for a nonuniform law using subset convolution.

    For each distinct-edge forest only the coefficients on subsets of
    that forest can contribute. At a set of s edges store the coefficient
    multiplied by denom**s. The recurrence for powers and inverses then
    uses just integer arithmetic.
    """
    vertices = tuple(1 << i for i in range(8))
    edges = tuple(i|j for i,j in combinations(vertices,2))
    masses = [1+((11*x+7*x*x+3)**3 % 23) for x in range(128)]
    denom = sum(masses)
    moments = {a:sum(m*(-1)**((x & a).bit_count()) for x,m in enumerate(masses))
               for a in range(256) if not a.bit_count()%2}
    assert all(moments[a] for a in edges)
    @lru_cache(None)
    def partitions(i):
        pairs = [(0,i)]
        j = i
        while j:
            pairs.append((j,i-j))
            j = (j-1)&i
        return tuple(pairs)
    def mul(p,q):
        return [sum(p[r]*q[s] for r,s in partitions(i)) for i in range(len(p))]
    def power(p,j):
        if j == 0:
            return [1]+[0]*(len(p)-1)
        if j == 1:
            return p
        u = power(p,j//2)
        return mul(mul(u,u),p) if j%2 else mul(u,u)
    def inverse(p):
        q = [1]
        for i in range(1,len(p)):
            q.append(-sum(p[r]*q[s] for r,s in partitions(i)[1:]))
        return q
    @lru_cache(None)
    def coefficient(forest):
        p = [1]
        b = [1]
        for i in range(1,1 << len(forest)):
            key = reduce(xor, (e for j,e in enumerate(forest) if i>>j & 1))
            p.append(moments[key]*denom**(i.bit_count()-1))
            b.append(p[-1] if key.bit_count() <= 2 else 0)
        conditional = mul(power(p,n),power(inverse(b),n-2))
        offset = mul(b,b)
        return Q(conditional[-1]-offset[-1],n*denom**len(forest))
    def average(forests):
        vals = [coefficient(tuple(sorted(f))) for f in forests]
        return sum(vals)/len(vals)
    def stars():
        for center in vertices:
            other = tuple(v for v in vertices if v!=center)
            for leaves in combinations(other,3):
                for tail in matchings(tuple(v for v in other if v not in leaves)):
                    yield tuple(center|v for v in leaves)+tail
    val = (7*average(matchings(vertices))-3*average(stars()))/4
    for e in edges:
        val -= Q(moments[e],28*denom)*average(matchings(tuple(v for v in vertices if not (v&e))))
        for g in edges:
            if not (e&g):
                sub = tuple(v for v in vertices if not (v&(e|g)))
                val += Q(moments[e]*moments[g],140*denom**2)*average(matchings(sub))
    assert val == Q(moments[255],denom)
    return val, coefficient.cache_info().currsize


if __name__ == "__main__":
    assert __debug__
    print("Star expansion monomials and sample sizes:",star_operators())
    print("Two-window conditional target:",two_windows())
    for d, mu, target in ((2,0,(2,3)),(3,0,(7,7)),(4,0,(10,8)),(4,Q(1,3),(9,9))):
        actual = jet_orders(d,max(target),mu)
        assert actual == target
        print("Full table orders",d,mu,actual)
    for n in (3,19):
        print("Eight-vertex expectation",n,four_test(n))
