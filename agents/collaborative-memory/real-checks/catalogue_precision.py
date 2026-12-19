"""Integer interval check of all 145 residual contexts in catalogue.py.

No libm transcendental values or floating linear solves enter the proof.
A floating inverse is used only to propose integers whose residual is checked.
"""
from math import ceil, floor, inf, isqrt, nextafter

import numpy as np

from catalogue import H, gram, input_data, solve

BITS = 80
ONE = 1 << BITS


def series(numerator, denominator):
    # Lower bound on 2 atanh(y) in units of 2^-80. Each step rounds down.
    assert 0 <= 3*numerator <= denominator
    y = numerator*ONE // denominator
    squared = y*y >> BITS
    power, result = y, 0
    for divisor in range(1, 49, 2):
        result += power // divisor
        power = power*squared >> BITS
    return 2*result


LOG_TWO = series(1, 3)
# The omitted tail is less than one grid unit at y=1/3.
assert 2*9*ONE < 49*8*3**49


def log_bounds(t):
    assert t >= ONE
    k = t.bit_length()-1-BITS
    base = ONE << k
    lower = k*LOG_TWO + series(t-base, t+base)
    return lower, lower+256*(k+1)


def asinh_bounds(t):
    if t < 0:
        a, b = asinh_bounds(-t)
        return -b, -a
    x = t + isqrt(t*t + ONE*ONE)
    return log_bounds(x)[0], log_bounds(x+1)[1]


class Box:
    """Inclusive interval on an integer grid. No floating arithmetic."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Box(self.lo+other.lo, self.hi+other.hi)

    def __mul__(self, other):
        products = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Box(min(products) >> BITS, -(-max(products) >> BITS))

    def __truediv__(self, other):
        assert other.lo > 0
        lower = self.lo*ONE // (other.lo if self.lo < 0 else other.hi)
        upper = -((-self.hi)*ONE // (other.lo if self.hi > 0 else other.hi))
        return Box(lower, upper)

    def minimum(self, other):
        return Box(min(self.lo, other.lo), min(self.hi, other.hi))

    def log(self):
        return Box(log_bounds(self.lo)[0], log_bounds(self.hi)[1])

    def sqrt(self):
        return Box(isqrt(self.lo*ONE), isqrt(self.hi*ONE)+1)


def fixed(n):
    value = int(n)*ONE
    return Box(value, value)


def inverse(g, ridge):
    """Integer residual for a 62-bit fixed-point approximate inverse."""
    a = g.astype(np.int64) + ridge*np.eye(H, dtype=np.int64)
    guess = np.linalg.inv(a)
    assert np.abs(guess).max() < 1
    values = np.rint(guess*(1 << 62)).astype(np.int64)
    # Signed high and unsigned low limbs avoid int64 overflow during multiplication.
    limb = 1 << 31
    assert (int(a.sum(axis=1).max())+1)*limb < 1 << 63
    high = a @ np.asfortranarray(values >> 31) - np.eye(H, dtype=np.int64)*limb
    low = a @ np.asfortranarray(values & (limb-1))
    assert int(np.abs(high).max())*limb + int(low.max()) < 1 << 63
    residual = int(np.abs(high*limb + low).max())
    # Every inverse entry has absolute error <= sqrt(H)*residual/(ridge*2^62).
    assert H <= 32**2
    error = (32*residual+ridge-1)//ridge
    print("ridge, max scaled residual, entry enclosure radius in units 2^-62", ridge, residual, error)

    def entry(i, j):
        q = int(values[i, j])
        return Box((q-error) << 18, (q+error) << 18)

    return entry


def enclose(g, beta):
    # Include both adjacent binary64 values around each serialized coefficient.
    coef = {k: Box(floor(nextafter(v, -inf)*ONE), ceil(nextafter(v, inf)*ONE))
            for k, v in beta.items()}
    inverses = [(f"ease{r}", inverse(g, r)) for r in (3, 30, 300)]
    pop = list(map(fixed, np.diag(g)))
    length = [fixed(n)/p for n, p in zip(g.sum(axis=1), pop)]
    one = fixed(1)
    constant = [coef["pop"]*p.log() + coef["root_pop"]*p.sqrt() + coef["basket"]*m.log()
                for p, m in zip(pop, length)]
    cache = {}

    def side(i, j):
        if (i, j) in cache:
            return cache[i, j]
        co = fixed(g[i, j])
        p = co/pop[i]
        cos = co/(pop[i]*pop[j]).sqrt()
        out = dict(log_co=(one+co).log(), p=p, lp=(one+fixed(20)*p).log(), cos=cos,
                   lcos=(one+fixed(25)*cos).log(), back=(one+fixed(20)*co/pop[j]).log(),
                   r_pop=pop[i].sqrt()*p, small=(one+fixed(1000)*p/(one+length[i])).log())
        for name, inv in inverses:
            w = fixed(-1)*inv(i, j)/inv(j, j)
            out[name] = w
            out["log_"+name] = Box(asinh_bounds(50*w.lo)[0], asinh_bounds(50*w.hi)[1])
        cache[i, j] = out
        return out

    def interval(i, j, c, first, last):
        # Two context-only columns and the intercept cancel in comparisons.
        a, b = side(i, c), side(j, c)
        value = constant[c]
        for k in a:
            value += coef[k]*(a[k]+b[k]) + coef["weak_"+k]*a[k].minimum(b[k])
        value += coef["product"]*(one+fixed(10000)*a["p"]*b["p"]/pop[c]).log()
        value += coef["shared"]*(one+a["p"].minimum(b["p"])*fixed(g[i, j])).log()
        slope = (coef["t_p"]/fixed(1+int(g[i, j]))
                 + coef["t_weak"]/fixed(1+int(min(g[i, c], g[j, c]))))
        bounds = [value + coef["t_log"]*fixed(t+1).log() + slope*fixed(t)
                  for t in range(int(first), int(last)+1)]
        return Box(min(v.lo for v in bounds), max(v.hi for v in bounds))

    return interval


def verify():
    rows, size, beta = input_data()
    proof = solve([gram(month, size) for month in rows], beta)
    interval = enclose(proof.g, beta)
    special = {int(idx): k for k, idx in enumerate(proof.order)}
    crossing = proof.symbols[2]
    margins = []
    for idx, (a, b) in enumerate(proof.q):
        cases = (0, 1) if idx in special else (None,)
        for bit in cases:
            selected = proof.base[idx] if bit is None else proof.policies[bit][special[idx]]
            floor_inside, ceiling_outside = [], []
            for c in range(H):
                if c in (a, b):
                    continue
                lo, hi = proof.lo[idx, c], proof.hi[idx, c]
                if bit is not None and c == crossing:
                    lo = hi = int(lo)+bit
                bound = interval(a, b, c, lo, hi)
                assert bound.lo <= bound.hi
                if c in selected:
                    floor_inside.append(bound.lo)
                else:
                    ceiling_outside.append(bound.hi)
            assert len(floor_inside) == 5
            margins.append(min(floor_inside)-max(ceiling_outside))
    assert len(margins) == 147 and min(margins)*2500 > ONE
    print("verified cases and minimum gap rounded down to 10^-9", len(margins),
          min(margins)*10**9//ONE)


if __name__ == "__main__":
    verify()
