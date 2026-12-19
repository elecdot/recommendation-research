"""Independent finite checks for the two totals and four conditional actions.

Only the final test invokes the implementation. All other calculations use
synthetic distributions, integer counts and rational bounds. No input files.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def totals_identity():
    """Convolve joint laws, including both perfect correlations."""
    cases = 0
    for a, b, c in product(range(7), repeat=3):
        d = 6 - a - b - c
        x, y = b + d, c + d
        if d < 0 or not (0 < x < 6 and 0 < y < 6):
            continue
        rho2 = Q((6*d - x*y)**2, x*(6-x)*y*(6-y))
        joint = {(0, 0): 1}
        for B in range(1, 7):
            nxt = {}
            for (i, j), z in joint.items():
                for u, v, w in ((0, 0, a), (1, 0, b), (0, 1, c), (1, 1, d)):
                    key = i+u, j+v
                    nxt[key] = nxt.get(key, 0) + z*w
            joint = nxt
            chi2 = l1 = Q()
            for (i, j), z in joint.items():
                ux = comb(B, i)*x**i*(6-x)**(B-i)
                uy = comb(B, j)*y**j*(6-y)**(B-j)
                base = Q(ux*uy, 36**B)
                diff = Q(z, 6**B) - base
                chi2 += diff**2/base
                l1 += abs(diff)
            assert l1**2 <= chi2 == sum(rho2**j for j in range(1, B+1))
            cases += 1
    print("two-total laws checked", cases)


def walk_counts(n, k, up=1):
    """Count weighted sign strings exceeding k in absolute value, ties included."""
    row = [1]
    for j in range(n+1):
        yield sum(c for i, c in enumerate(row) if abs(2*i-j) >= k)
        row = [x+up*y for x, y in zip(row+[0], [0]+row)]


def reverse_identity():
    """Condition on H+ to compute all four events, including their intersection."""
    a, b, eta = Q(4, 5), Q(1, 8), Q(1, 4)
    v = 1-2*eta
    for n, k in ((25, 8), (101, 17)):
        q = [Q(c, 2**j) for j, c in enumerate(walk_counts(n, k))]
        cells = {}
        for t in (a, -a, b, -b):
            r = (1+t)/2
            mass = [comb(n, j)*r**j*(1-r)**(n-j) for j in range(n+1)]
            cells[t] = [
                sum(z*(q[j] if plus else 1-q[j])*(q[n-j] if minus else 1-q[n-j])
                    for j, z in enumerate(mass))
                for plus, minus in product((0, 1), repeat=2)
            ]
            assert sum(cells[t]) == 1
        g = {t: u[2]-u[1] for t, u in cells.items()}
        xi = v*g[b]/g[a]
        assert 0 < xi < eta
        for i in range(4):
            p, m = cells[a][i], cells[-a][i]
            assert eta*(p+m) + v*cells[b][i] == (
                (eta+xi)*p + (eta-xi)*m + v*cells[-b][i]
            )
        # These finite checks verify the identity only, not the limiting signs.
        print("same four cells", n, k, "intersection", float(cells[a][3]))


def cdf(B, p, k):
    """Binomial CDF bracket from a dyadic enclosure of p."""
    unit = 2**64
    low = int(unit*p)
    assert low <= unit*p <= low+1 <= unit

    def value(a):
        b = unit-a
        return Q(b**(B-k)*sum(comb(B, i)*a**i*b**(k-i) for i in range(k+1)), unit**B)

    return value(low+1), value(low)


def cells_bound():
    n, B, k = 811, 4096, 46
    balanced = list(walk_counts(n, k))
    q = [Q(c, 2**j) for j, c in enumerate(balanced)]
    # A feasible chord and a global affine minorant give the same LP value.
    x = Q(3*n, 8)
    assert 303 < x < 305
    slope = (q[305]-q[303])/2
    assert all(q[303]+(i-303)*slope <= w for i, w in enumerate(q))
    floor = q[303]+(x-303)*slope
    level = Q(1, 80)
    size = cdf(B, floor, 20)[1]
    next_size = cdf(B, floor, 21)[0]
    assert size < level < next_size

    # Given H=j, nonzero rows have upwards probability 5/6 or 1/2.
    def tail(weights, zero, multiplier, den):
        return Q(sum(comb(n, j)*zero**(n-j)*multiplier**j*c
                     for j, c in enumerate(weights)), den**n)

    rare = tail(walk_counts(n, k, up=5), 114, 1, 120)
    frequent = tail(balanced, 2, 19, 40)
    win = cdf(B, rare, 20)[0]
    conflict = cdf(B, frequent, 20)[1]
    assert win > Q("0.99891927") and conflict < Q(1, 10**150)

    def union_upper(t):
        return 12 / sum(t**i / factorial(i) for i in range(33))

    w, eps = Q(55, 1000), Q(3, 1000)
    debit = union_upper(B*w**2/2)
    bad = union_upper(B*eps**2/(2*(Q(1, n)+Q(1, 900))))
    assert debit < Q(1, 40) and bad < Q("0.004617")
    margin = (Q(1, 4)-3*(w+eps))/(1+3*(w+eps))
    assert margin == Q(38, 587) > Q(1, 20)
    assert win-conflict-bad > Q("0.9943")
    print("floor, size20, size21", float(floor), float(size), float(next_size))
    print("win, conflict, bad, lower", *(float(z) for z in (win, conflict, bad, win-conflict-bad)))


def implementation():
    """Exercise both cutoffs with feasible reports and near-zero pooled means."""
    from context_tail import intervals, recommend, retain

    n, B = 811, 4096
    profiles = list(product((-1, 1), repeat=3))

    def reports(minus, plus):
        for side, count in ((-1, minus), (1, plus), (0, B-minus-plus)):
            pool = [s for s in profiles if side == 0 or prod(s) == side]
            for i in range(count):
                x, y, z = pool[i % len(pool)]
                # Neutral reports use 101 complete cubes and three equal rows.
                yield tuple((n if side else 3)*u for u in (x, y, z, y*z, x*z, x*y))

    for minus, plus in product((20, 21), repeat=2):
        archive = retain(reports(minus, plus), n, B)
        assert (archive.k, archive.below, archive.above) == (46, minus, plus)
        assert max(map(abs, archive.totals)) <= n*B*Q(3, 1000)
        actions = recommend(intervals(archive), Q(1, 20))
        expect = ("unresolved" if minus == plus else "switch" if minus < plus else "stay")
        assert len(actions) == 4 and set(actions.values()) == {expect}
    print("four feasible archives, sixteen actions checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    totals_identity()
    reverse_identity()
    cells_bound()
    implementation()
