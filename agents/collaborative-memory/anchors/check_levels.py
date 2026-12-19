"""Exact checks for finite-levels.tex. Uses integers and rational synthetic laws only."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, prod, sqrt, log


def falling(n, k):
    return factorial(n) // factorial(n-k) if k <= n else 0


def bin_mass(n, j, a):
    return comb(n, j)*a**j*(1-a)**(n-j)


def solve(rows, width):
    """Solve an exact augmented system. Assign zero to free variables."""
    pivots = {}
    for row in rows:
        row = list(map(F, row))
        assert len(row) == width+1
        for k in range(width):
            z = row[k]
            if not z:
                continue
            if k not in pivots:
                pivots[k] = [a/z for a in row]
                break
            row = [a-z*b for a,b in zip(row,pivots[k],strict=True)]
        else:
            if row[-1]:
                return None
    out = [F(0)]*width
    for k,row in sorted(pivots.items(),reverse=True):
        out[k] = row[-1] - sum(a*b for a,b in zip(row[:-1],out,strict=True))
    return out


def recovery(n, d, levels):
    """Solve the flat Hermite equations and independently check the binomial system."""
    def hermite():
        for a in levels:
            x = a/(1-a)
            for r in range(d):
                yield [falling(k,r)*x**(k-r) if k >= r else 0 for k in range(n)] + [
                    (1+x)**(n-1) if r == 0 else 0]

    ans = solve(hermite(),n)
    if ans is None:
        return None
    coeff = [F(0)] + [ans[j-1]/(j*comb(n,j)) for j in range(1,n+1)]
    for a in levels:
        for r in range(1,d+1):
            assert sum(coeff[j]*bin_mass(n,j,a)*falling(j,r)
                       for j in range(n+1)) == (a if r==1 else 0)
    return coeff


def poly_product(*polys):
    result = [1]
    for p in polys:
        out = [0]*(len(result)+len(p)-1)
        for i,j in product(range(len(result)),range(len(p))):
            out[i+j] += result[i]*p[j]
        result = out
    return result


def evaluate(poly,x):
    return sum(c*x**i for i,c in enumerate(poly))


def exact_quotient(poly,monic):
    p = list(poly)
    out = [0]*(len(poly)-len(monic)+1)
    while len(p) >= len(monic):
        value = p[-1]
        out[len(p)-len(monic)] = value
        for j,k in enumerate(monic):
            p[j+len(p)-len(monic)] -= value*k
        assert p.pop()==0
    assert not any(p)
    return out


def systems():
    levels = (F(1,5),F(2,7),F(3,5),F(8,9))
    tests = 0
    for d,L in product(range(2,6),range(1,5)):
        for n in range(1,d*L+2):
            for nodes in (levels[:L],tuple(1-a for a in levels[:L])):
                c = recovery(n,d,nodes)
                assert (c is not None) == (n==1 or L==1 or n>=L*d)
                tests += 1
        n = 2*L
        b = [sum(bin_mass(n,j,a) for a in levels[:L])/L for j in range(n+1)]
        moments = [sum(prob*F(falling(j,k),falling(n,k))
                       for j,prob in enumerate(b)) for k in range(n+1)]
        # Fit the monic annihilating polynomial and recover the original rates.
        coeff = solve([moments[i:i+L]+[-moments[i+L]] for i in range(L)],L)
        assert coeff+[1] == poly_product(*[[-a,1] for a in levels[:L]])
    print("Flat Hermite systems tested", tests, "including both signs")

    # At L=d=3 and n=8, symmetric odds yield an exceptional configuration.
    for u in map(F,[2,5]):
        nodes = (1/u,1,u)
        derivative = poly_product(*[[-x,1] for x in nodes for _ in range(2)])
        primitive = [0]+[F(p,k+1) for k,p in enumerate(derivative)]
        a,b,c = [evaluate(primitive,x) for x in nodes]
        ratio = (c-b)/(b-a)
        assert ratio == u**5*(7+7*u+2*u*u)/(7*u*u+7*u+2)
        wanted = ((1+u)**7-2**7)/(2**7-(1+1/u)**7)
        assert (ratio>wanted if u==2 else ratio<wanted)
        print("Exceptional odds endpoint",u,"difference",ratio-wanted)


@cache
def positive(theta,j):
    """Distribution of both positive-group sums by literal row convolution."""
    a,b,c = theta
    law = {(x,y):(1+a*x+b*y+c*x*y)/4 for x,y in product((-1,1),repeat=2)}
    assert min(law.values())>0 and sum(law.values())==1
    out = {(0,0):F(1)}
    for _ in range(j):
        new = {}
        for (x,y),mass in out.items():
            for (s,t),prob in law.items():
                key = (x+s,y+t)
                new[key] = new.get(key,0) + mass*prob
        out = new
    return out


def report(n,types):
    """Each triple specifies a weight, pivot rate and positive-group prior."""
    assert sum(w for w,a,g in types)==1
    plus, target = {}, F(0)
    for w,a,g in types:
        assert 0<=a<=1 and min(g.values())>=0 and sum(g.values())==1
        for theta,prob in g.items():
            target += w*a*prob*theta[2]
            for j in range(n+1):
                m = w*prob*bin_mass(n,j,a)
                for (x,y),r in positive(theta,j).items():
                    key = (j,x,y)
                    plus[key] = plus.get(key,0)+m*r
    out = {}
    for (j,x,y),p in plus.items():
        k = n-j
        for u,v in product(range(k+1),repeat=2):
            out[j,x,y,2*u-k,2*v-k] = p*comb(k,u)*comb(k,v)/4**k
    assert sum(out.values())==1
    return out,target


GRID = tuple(F(i,8) for i in range(-2,3))
DER = dict(zip(GRID,(F(2,3),F(-16,3),F(0),F(16,3),F(-2,3)),strict=True))
ETA = F(1,100000)
L1,L2 = F(1,3),F(2,3)
HALF = F(1,2)


def grid_prior(z=0,xy=0):
    """G + z D1 + xy D2. Fourth-degree derivatives on the grid are exact."""
    for k in range(5):
        assert sum(x**k*d for x,d in DER.items())==int(k==1)
    out = {}
    for a,b,c in product(GRID,repeat=3):
        out[a,b,c] = (F(1,125) + z*DER[c]*(not a and not b)
                      + xy*DER[a]*DER[b]*(not c))
    return out


def witnesses():
    # n=3, d=2, two known levels, known weights. The two report laws agree.
    pair = []
    for v in (-2*ETA,2*ETA):
        pair.append(report(3,[(HALF,L1,grid_prior(-v,-3*v/2)),
                              (HALF,L2,grid_prior(2*v,-3*v/4))]))
    (left,t1),(right,t2) = pair
    assert left==right and (t1,t2)==(-ETA,ETA)
    print("Exact collision",len(left),"outcomes, targets",t1,t2)
    # A pivot almost surely positive cannot help, even at n=4.
    pair = [report(4,[(1,F(1),grid_prior(-3*v,v))]) for v in (-ETA,ETA)]
    assert pair[0][0]==pair[1][0] and pair[0][1]-pair[1][1]==6*ETA
    # At n=4, the two-level problem becomes solvable. The split alternatives
    # below are allowed under unrestricted mixing, not under the two-level model.
    n = 4
    baseline = [(HALF,L1,grid_prior()),(HALF,L2,grid_prior())]
    origin,t0 = report(n,baseline)
    assert t0==0 and min(origin.values())>0
    coeff = recovery(n,2,[L1,L2])
    delta = poly_product([-L1,1],[-L2,1])
    squared = poly_product(delta,delta)
    R = [sum(c*F(falling(j,k),falling(n,k)) for k,c in enumerate(squared))
         for j in range(n+1)]
    # Form both residual polynomials by expanding the binomial masses.
    constant = 0
    for r in (1,2):
        poly = [0]*(n+1)
        for j in range(1,n+1):
            for k in range(n-j+1):
                poly[j+k] += coeff[j]*comb(n,j)*falling(j,r)*comb(n-j,k)*(-1)**k
        poly[1] -= int(r==1)
        constant += sum(map(abs,exact_quotient(poly,delta)))
    assert constant>0
    print("n=4 weights",*[str(c) for c in coeff],"bias coefficient",constant)
    alternatives = [baseline,[(HALF,L1,grid_prior(ETA)),(HALF,L2,grid_prior(-ETA))],
                    [(HALF,F(0),grid_prior(ETA)),(HALF,F(1),grid_prior(-ETA))]]
    deviations = []
    for h in map(lambda j:F(1,j),(8,16,32,64,128)):
        a = L1
        slope = (n*a-1)/(a*(1-a))
        mixed = -1/(a*(1-a))
        types = [(HALF,L2,grid_prior())]+[
            (HALF/2,a+t*h,grid_prior(ETA*(t+h*slope),ETA*h*mixed)) for t in (-1,1)]
        alternatives.append(types)
        actual,th = report(n,types)
        assert th==HALF*ETA*h*a*(n-1)/(1-a)
        D = {k:(actual[k]-origin[k])/h**2 for k in origin}
        diverg = sum(D[k]**2/origin[k] for k in origin)
        assert diverg>0
        print("Perturbation",h,"shift slope",th/h,"chi-square / h^4",float(diverg))
        deviations.append((h,D))
    # The unscaled probability difference has degree at most five and no
    # constant. Verifying a cubic fit after division by h^2 at five nonzero
    # points proves exact cancellation of the first derivative in every cell.
    four = deviations[:4]
    check,expected = deviations[-1]
    scaled = [prod((check-k)/(h-k) for k,_ in four if h!=k) for h,_ in four]
    assert all(sum(w*t[cell] for w,(_,t) in zip(scaled,four,strict=True))==val
               for cell,val in expected.items())
    for types in alternatives:
        out,t = report(n,types)
        proxy = sum(prob*coeff[j]*x*y for (j,x,y,u,v),prob in out.items())
        spread = sum(prob*R[j] for (j,x,y,u,v),prob in out.items())
        assert spread==sum(w*evaluate(delta,a)**2 for w,a,g in types)
        assert (proxy-t)**2 <= constant**2*spread
    print("Certificate identity and bias bound checked on",len(alternatives),"mixtures")


def two_rows():
    cases = 0
    for a,plus,minus in product([F(i,40) for i in range(41)],[-1,F(1,2),1],[-1,0,1]):
        q = 2*a*(1-a)
        gap = q*(plus+minus)-(a*plus+(1-a)*minus)
        assert gap==(1-2*a)*(a*plus-(1-a)*minus)
        assert gap*gap<=1-2*q
        if (plus,minus)==(1,-1):
            assert gap*gap==1-2*q
        cases+=1
    B = 4096
    alpha = .05
    radius = 2*sqrt(2*log(4/alpha)/B)+sqrt(2*sqrt(log(2/alpha)/(2*B)))
    assert .2985<radius<.2986
    print("Two-counter checks", cases, "radius at qhat=1/2",radius)


if __name__=="__main__":
    systems()
    witnesses()
    two_rows()
