"""Exact finite equalities for three questions. Only standard library arithmetic."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod


ROWS = list(product((-1, 1), repeat=3))
SIGN = [prod(x) for x in ROWS]
PLUS = tuple(i for i, s in enumerate(SIGN) if s == 1)
MINUS = tuple(i for i, s in enumerate(SIGN) if s == -1)
PHI = [(*x, *(s*y for y in x)) for x, s in zip(ROWS, SIGN, strict=True)]


def mass(weights):
    return sum(v for v in weights.values() if v > 0)


def update(out, key, add):
    out[key] += add


def null(n):
    """Apply the exact adjoint to a Dirichlet(2,...,2) probability bump."""
    ans = Counter()
    for direction, cells in ((1, PLUS), (-1, MINUS)):
        weights = {(2,)*8: F(direction*n, 8)}
        # Adjoints act in reverse order relative to the derivatives.
        for i, cell in reversed(list(enumerate(cells))):
            step = Counter()
            for gamma, val in weights.items():
                assert gamma[cell] == 2
                scale = F(sum(gamma)-1, n-i)
                reduced = tuple(x-(j == cell) for j, x in enumerate(gamma))
                update(step, gamma, val*(1+scale))
                update(step, reduced, -val*scale)
            weights = step
        for gamma,val in weights.items():
            update(ans, gamma, val)
    assert sum(ans.values()) == 0
    assert sum(weight*F(sum(a*b for a,b in zip(g,SIGN,strict=True)), sum(g))
               for g,weight in ans.items()) == 1
    return {k:v/mass(ans) for k,v in ans.items() if v}


def multinomial(counts):
    return factorial(sum(counts))//prod(factorial(k) for k in counts)


def gram(counts):
    return tuple(sum(n*x for n,x in zip(counts, col, strict=True)) for col in zip(*PHI))


def histograms(n):
    for selections in combinations_with_replacement(range(8), n):
        yield tuple(selections.count(j) for j in range(8))


def exposed(weights, size):
    table = Counter()
    norm = {g:w/F(comb(sum(g)+size-1, size)) for g,w in weights.items()}
    for counts in histograms(size):
        value = sum(a*prod(comb(t+k-1, k) for t,k in zip(g,counts,strict=True))
                    for g,a in norm.items())
        table[gram(counts)] += value
    assert sum(table.values()) == 0
    return len(table), sum(map(abs, table.values()))/2


def radius_four():
    # Two signed priors by inclusion-exclusion on each four-atom class.
    weights = {}
    for direction, cells in ((1, PLUS), (-1, MINUS)):
        for k in range(1,5):
            for subset in combinations(cells, k):
                weights[subset] = direction*(-1)**(4-k)*k**4
    assert mass(weights) == 680
    output = Counter()
    for atomset, weight in weights.items():
        for outcome in product(atomset, repeat=4):
            output[gram([outcome.count(i) for i in range(8)])] += weight//len(atomset)**4
    assert all(v == 0 for v in output.values())
    contrast = sum(v*SIGN[k[0]] for k, v in weights.items() if v > 0)
    assert F(contrast, mass(weights)) == F(3, 85)
    coeffs = (-1, 0, 8, -72, 896)
    for support in range(1, 5):
        error = sum(F(comb(support,k)*v,support**k) for k,v in enumerate(coeffs))
        assert error == (-1)**support

    def correction(c):
        # Coefficient of the homogeneous degree-four polynomial.
        if sum(c) != 4:
            return 0
        return sum(coeffs[k] * multinomial([v-(i in cells) for i,v in enumerate(c)])
                   for k in range(5) for cells in combinations(range(4), k)
                   if all(c[i] for i in cells))

    estimates = {}
    for counts in histograms(4):
        result = F(sum(n*s for n,s in zip(counts,SIGN,strict=True)),4)
        adjust = correction([counts[i] for i in PLUS])-correction([counts[i] for i in MINUS])
        result -= F(3,85)*F(adjust,multinomial(counts))
        assert estimates.setdefault(gram(counts), result) == result
    assert len(estimates)==329
    print("size 4, distinct tables, exact minimax radius", len(estimates), F(3,85))


def linked():
    """One random split is exactly unbiased for each fixed population multiset."""
    for n in range(2,8):
        vals = [(1,1),(1,-1),(-1,1),(-1,-1)]
        for seq in combinations_with_replacement(vals,n):
            orig = F(sum(a*b for a,b in seq),n)
            for k in range(1,n):
                total = F(0)
                for chosen in combinations(range(n),k):
                    x, y = zip(*seq)
                    a, b = F(sum(x[i] for i in chosen),k), F(sum(y[i] for i in chosen),k)
                    c, d = (sum(x)-k*a)/(n-k), (sum(y)-k*b)/(n-k)
                    total += (a-c)*(b-d)/(F(1,k)+F(1,n-k)) + (a*d+c*b)/2
                assert total / comb(n, k) == orig
    print("all fixed paired-sign multisets, sizes 2 through 7, every split: passed")


if __name__ == "__main__":
    radius_four()
    linked()
    for n in (4, 5, 6, 8):
        weights = null(n)
        gain = sum(v*F(sum(a*b for a,b in zip(g,SIGN,strict=True)),sum(g))
                   for g,v in weights.items() if v > 0)
        count, distance = exposed(weights,n)
        assert distance == 0 and gain > 0
        _, other = exposed(weights,n+1)
        assert other > 0
        print(f"n={n} tables={count} T=±{gain} same-size TV={distance} next-size TV={other}")
