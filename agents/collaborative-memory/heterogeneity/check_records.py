"""Exact checks of comparison records. No input files or random draws."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, factorial, floor, prod


def histograms(n, d):
    if d == 1:
        yield (n,)
    else:
        for k in range(n + 1):
            for h in histograms(n - k, d - 1):
                yield (k,) + h


def multinomial(h):
    return factorial(sum(h)) // prod(map(factorial, h))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def sign(t):
    return (t > 0) - (t < 0)


def polarization(h, base):
    """Order-n finite difference, moved into the interior by base."""
    for z in product(*(range(k + 1) for k in h)):
        w = (-1) ** (sum(h) - sum(z)) * prod(map(comb, h, z))
        # The atom is u/sum(u), with weight w*sum(u)**n.
        yield tuple(a + b for a, b in zip(base, z, strict=True)), w


def matching_priors():
    # Injective scalar feature. Some ties with the same table have distinct
    # histograms. The two distinguished nonties have opposite actions feasible.
    phi = (-2, -1, 1, 2)
    f = (1, -1, -1, 1)
    base = (3, 1, 1, 3)
    h0, h1 = (3, 0, 0, 3), (2, 1, 1, 2)
    n = sum(h0)
    weights = Counter()
    for h, d in [(h0, 1), (h1, -1)]:
        for u, w in polarization(h, base):
            weights[u] += d * w
    atoms = [(u, w) for u, w in weights.items() if w]
    masses = [
        sum(abs(w) * sum(u) ** n for u, w in atoms if sign(w) == t)
        for t in (1, -1)
    ]
    mass = masses[0]
    assert mass == masses[1] > 0
    contrasts = [Q(dot(u, f), sum(u)) for u, _ in atoms]
    assert (min(contrasts), max(contrasts)) == (Q(1, 5), Q(5, 7))
    raw = Counter()
    report = Counter()
    tied = Counter()
    tie_mass = Counter()
    expected_value = Counter()
    majority_gap = Q(0)
    audit_gap = Q(0)
    for theta in set(contrasts):
        for k in range(n + 1):
            a = (1 + theta) ** k * (1 - theta) ** (n - k)
            b = (1 - theta) ** k * (1 + theta) ** (n - k)
            posterior = theta * (a - b) / (a + b)
            assert sign(posterior) == sign(2 * k - n)
            if 2 * k != n:
                assert abs(posterior) >= theta**2
    for h in histograms(n, len(phi)):
        y, r = dot(h, phi), dot(h, f)
        if r == 0:
            tied[y] += 1
        for u, w in atoms:
            # Both the raw order probabilities and the gap in values are
            # computed directly, without the finite-difference identity.
            d = w * prod(map(pow, u, h)) * multinomial(h)
            raw[h] += d
            report[y, sign(r), h if r == 0 else ()] += d
            if not r:
                tie_mass[sign(w)] += abs(d)
            expected_value[sign(w)] += abs(d) * Q(dot(u, f) * sign(r), 2 * sum(u))
            majority_gap += d * Q(dot(u, f) * sign(r), 2 * sum(u))
            audit_gap += d * (Q(abs(r), n) - (r == 0)) / 2
    assert max(tied.values()) > 1
    assert {h: d for h, d in raw.items() if d} == {
        h0: factorial(n), h1: -factorial(n)
    }
    assert not any(report.values())
    assert majority_gap == audit_gap == factorial(n) // 3
    assert majority_gap == expected_value[1] - expected_value[-1]
    assert tie_mass[1] == tie_mass[-1] > 0
    q = Q(tie_mass[1], mass)
    # A negative majority is possible at y=0, where both distinguished
    # histograms lie. Even revealing all one-sided tables preserves equality.
    h2 = (0, 3, 3, 0)
    assert dot(h2, f) < 0 and dot(h2, phi) == dot(h0, phi) == dot(h1, phi)
    print(
        f"atoms={len(atoms)} mass={mass} report_cells={len(report)} "
        f"tied_histograms={sum(tied.values())} tied_tables={len(tied)} "
        f"tie_probability={q} value_gap={majority_gap / mass}"
    )


# Polynomials in u=p_0, v=p_1, with p_2=1-u-v. Dictionary keys are exponents.
def combine(*terms):
    total = Counter()
    for scale, poly in terms:
        for h, w in poly.items():
            total[h] += scale * w
    return {h: w for h, w in total.items() if w}


def times_p(poly, x):
    pu = {(i + 1, j): w for (i, j), w in poly.items()}
    pv = {(i, j + 1): w for (i, j), w in poly.items()}
    if x == 2:
        return combine((1, poly), (-1, pu), (-1, pv))
    return (pu, pv)[x]


def restrict(ambient):
    terms = []
    for (i, j, k), w in ambient.items():
        poly = {(i, j): 1}
        for _ in range(k):
            poly = times_p(poly, 2)
        terms.append((w, poly))
    return combine(*terms)


def step(poly, x, degree):
    # The tangent vector is (1{x=0}-u,1{x=1}-v).
    tangent = Counter()
    for (i, j), w in poly.items():
        tangent[i, j] -= (i + j) * w
        if x == 0 and i:
            tangent[i - 1, j] += i * w
        if x == 1 and j:
            tangent[i, j - 1] += j * w
    return combine((1, poly), (Q(1, degree), tangent))


def filtered(n):
    # The trade deletes either (-1,1) or (0,0), keeping their sum.
    s = n - 2
    cuts = [((1, -1, 1), 0), ((0, 0, 1), Q(1, 4))]
    width = Q(1, 2)

    def outcome(h):
        t = [dot(h, f) - n * c for f, c in cuts]
        near = min(map(abs, t)) <= width
        return h[2] - h[0], tuple(map(sign, t)), h if near else ()

    cells = defaultdict(dict)
    for h in histograms(n, 3):
        cells[outcome(h)][h] = multinomial(h)
    residual = defaultdict(Counter)
    for i, j, k in histograms(s, 3):
        for h, d in [((i + 1, j, k + 1), 1), ((i, j + 2, k), -1)]:
            residual[outcome(h)][i, j, k] += d * multinomial((i, j, k))

    boundary = width + 2
    factors = [
        (f, ell) for f, c in cuts
        for ell in range(ceil(n * c - boundary), floor(n * c + boundary) + 1)
    ]
    active = needs_second = wrong_scale = 0
    for cell, ambient in cells.items():
        poly = restrict(ambient)
        left = step(step(poly, 0, n), 2, n - 1)
        right = step(step(poly, 1, n), 1, n - 1)
        poly = combine((1, left), (-1, right))
        coeffs = {h: w for h, w in residual[cell].items() if w}
        assert poly == restrict(coeffs)
        active += bool(poly)
        needs_second += any(abs(dot(h, cuts[0][0])) > boundary for h in coeffs)
        # Negative control. Replace ell/s by ell/n in the shift alone.
        wrong_scale += any(
            all(n * dot(h, f) != s * ell for f, ell in factors) for h in coeffs
        )
        for f, ell in factors:
            if not poly:
                break
            terms = [(fx, times_p(step(poly, x, s), x)) for x, fx in enumerate(f)]
            poly = combine(*terms, (Q(-ell, s), poly))
            coeffs = {
                h: w * Q(dot(h, f) - ell, s)
                for h, w in coeffs.items() if dot(h, f) != ell
            }
            assert poly == restrict(coeffs)
        assert not coeffs and not poly
    assert 0 < needs_second <= active <= len(cells)
    assert wrong_scale > 0
    print(
        f"n={n} cells={len(cells)} with_boundary_terms={active} "
        f"need_second={needs_second} wrong_scale={wrong_scale} "
        f"factors={len(factors)} residuals=0"
    )


if __name__ == "__main__":
    matching_priors()
    for size in (8, 9, 10):
        filtered(size)
