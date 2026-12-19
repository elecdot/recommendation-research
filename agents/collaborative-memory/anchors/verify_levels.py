"""Independent rational checks of finite-levels.tex using raw star reports."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb


def augmented_det(odds):
    """Use the binomial equations, scaling the r-th row by 1/r!."""
    matrix = []
    for x in odds:
        a = x / (1 + x)
        for r in (1, 2, 3):
            matrix.append(
                [comb(8, j) * comb(j, r) * a**j * (1-a)**(8-j) for j in range(1, 9)]
                + [a * (r == 1)]
            )
    det = F(1)
    for j, row in enumerate(matrix):
        if not row[j]:
            k = next((k for k in range(j+1, 9) if matrix[k][j]), None)
            if k is None:
                return F(0)
            matrix[j], matrix[k] = matrix[k], row
            row = matrix[j]
            det = -det
        det *= row[j]
        for lower in matrix[j+1:]:
            factor = lower[j] / row[j]
            for k in range(j, 9):
                lower[k] -= factor * row[k]
    return det


def check_exceptions():
    for u in (F(2), F(5)):
        value = augmented_det((1/u, F(1), u))
        assert value * (u-3) > 0
        print("Symmetric odds u =", u, "det =", value)
    for t in (F(1, 4), F(1, 2), F(1)):
        value = augmented_det((t, 2*t, 4*t))
        ratio = ((1+4*t)**7 - (1+2*t)**7) / ((1+2*t)**7 - (1+t)**7)
        assert value * (ratio - F(232, 11)) > 0
        assert value * (t - F(3, 4)) > 0
        print("Scaled odds t =", t, "det =", value, "ratio =", ratio)


def grid():
    """Sparse exact derivatives for degree <=3. Coordinates x,y,z,yz,xyz."""
    h = F(1, 8)
    for s in (-1, 1):
        yield (0, 0, 0, 0, s*h), 8*s/(12*h), 0, 0
        yield (0, 0, 0, 0, 2*s*h), -s/(12*h), 0, 0
    for s, t in product((-1, 1), repeat=2):
        yield (s*h, 0, 0, t*h, 0), 0, s*t/(4*h**2), 0
    for s, t, u in product((-1, 1), repeat=3):
        yield (s*h, t*h, u*h, 0, 0), 0, 0, s*t*u/(8*h**3)


def star(theta, a):
    """Raw row convolution as a cubic in the change to a. No count conditioning."""
    tx, ty, tz, tyz, txyz = theta
    rows = []
    target = F(0)
    for A, x, y, z in product((-1, 1), repeat=4):
        feature = (A, x, y, z, A*x, A*y, A*z)
        mass = F(1, 8)
        if A == 1:
            mass *= 1 + tx*x + ty*y + tz*z + tyz*y*z + txyz*x*y*z
            target += mass*x*y*z
        assert mass > 0
        rows.append((feature, mass * (a if A == 1 else 1-a), A * mass))
    assert target == txyz
    law = defaultdict(lambda: [F(0)]*4)
    for i, j, k in combinations_with_replacement(range(16), 3):
        times = (1, 3, 6)[len({i, j, k})-1]
        (u, p, q), (v, r, s), (w, t, h) = rows[i], rows[j], rows[k]
        cell = tuple(x+y+z for x, y, z in zip(u, v, w, strict=True))
        co = law[cell]
        co[0] += times*p*r*t
        co[1] += times*(q*r*t + p*s*t + p*r*h)
        co[2] += times*(q*s*t + q*r*h + p*s*h)
        co[3] += times*q*s*h
    assert list(map(sum, zip(*law.values(), strict=True))) == [1, 0, 0, 0]
    return law


def check_reports():
    a, delta, g = F(2, 5), F(1, 10000), F(1, 16)
    shift = F(1, 8)
    atoms = list(grid())
    assert len(atoms)*g == 1
    assert [sum(row[k] for row in atoms) for k in range(1, 4)] == [0, 0, 0]
    assert sum(g*theta[-1] for theta, *_ in atoms) == 0
    collision = defaultdict(F)
    split = defaultdict(lambda: [F(0)]*5)
    gap, target_slope = F(0), F(0)
    for theta, d1, d2, d3 in atoms:
        left, right = star(theta, a), star(theta, 1-a)
        # Equal weights at two known levels. Difference of the two priors.
        h = delta * (d1 - d2 + F(d3, 2))
        assert g > F(3, 2)*abs(h)
        gap += h * (a - F(3, 2)*(1-a)) * theta[-1]
        for cell in left:
            collision[cell] += h*(left[cell][0] - F(3, 2)*right[cell][0])
        # One known level vs its split. Coefficients of b^0 through b^4.
        v = -(d2 + (1-3*a)*d1)/(a*(1-a))
        assert g > delta * (abs(d1) + shift*abs(v))
        target_slope += delta*(d1 + a*v)*theta[-1]
        for cell, co in left.items():
            for side in (-1, 1):
                for r, c in enumerate(co):
                    split[cell][r] += (g + side*delta*d1)*c*side**r/2
                    split[cell][r+1] += delta*v*c*side**r/2
    assert len(collision) == len(split) == 560
    assert not any(collision.values()) and gap == -delta/2
    assert target_slope == delta*2*a/(1-a)
    assert list(map(sum, zip(*split.values(), strict=True))) == [1, 0, 0, 0, 0]
    assert all(c[0] > 0 and c[1] == c[4] == 0 for c in split.values())
    chi4 = sum(c[2]**2/c[0] for c in split.values())
    assert chi4 > 0
    print("Raw star outcomes", len(split), "collision gap", gap)
    print("Split target slope", target_slope, "leading chi-square coefficient", chi4)
    # For n=d=3 the one-level rule uses only J=1.
    proxy = spread = F(0)
    for (A, x, y, z, ax, ay, az), co in split.items():
        j = (A+3)//2
        mass = sum(c*shift**r for r, c in enumerate(co))
        assert mass > 0
        if j == 1:
            proxy += mass*(x+ax)*(y+ay)*(z+az)/(24*(1-a)**2)
        spread += mass*(F(j*(j-1), 6) - 2*a*j/3 + a*a)
    assert spread == shift**2
    assert abs(proxy-target_slope*shift) <= (3-a)/(1-a)**2 * shift
    assert proxy != target_slope*shift
    print("Off-model spread", spread, "proxy", proxy, "target", target_slope*shift)


if __name__ == "__main__":
    check_exceptions()
    check_reports()
