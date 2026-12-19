"""Independent rational checks of the flag experiment on synthetic market laws.

Only the last function imports the programs under review. Run without -O.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import comb, isclose, sqrt
from pathlib import Path


N, B, K = 32, 1024, 10


def release(theta, bias=Q(0)):
    """Multiply the two-variable row polynomial from all eight profile masses."""
    theta = Q(theta)
    row = defaultdict(int)
    means = [0] * 7
    den = 8 * theta.denominator * bias.denominator
    for x, y, z in product((-1, 1), repeat=3):
        weight = ((theta.denominator + theta.numerator*x*y*z) *
                  (bias.denominator + bias.numerator*x))
        assert weight >= 0
        if weight:
            row[(x+y*z)//2, (x-y*z)//2] += weight
        for i, val in enumerate((x, y, z, y*z, x*z, x*y, x*y*z)):
            means[i] += val * weight
    assert sum(row.values()) == den
    assert [Q(v, den) for v in means] == [bias, 0, 0, theta*bias, 0, 0, theta]
    assert N * sum(v*v for v in means[:6]) <= 4 * den**2
    counts = {(0, 0): 1}
    for _ in range(N):
        nxt = defaultdict(int)
        for (i, j), w in counts.items():
            for (a, b), f in row.items():
                nxt[i+a, j+b] += w*f
        counts = nxt
    assert sum(counts.values()) == den**N
    return {state: Q(w, den**N) for state, w in counts.items()}


def events(law, k=K):
    plus = minus = both = joint_nonzero = Q(0)
    for (a, b), p in law.items():
        if abs(a) >= k:
            plus += p
        if abs(b) >= k:
            minus += p
        if min(abs(a), abs(b)) >= k:
            both += p
        if a*b:
            joint_nonzero += p
    return plus, minus, both, joint_nonzero


def competitor():
    """Solve the two marginal equations in barycentric coordinates."""
    q = events(release(1))[0]
    assert q == Q(236618693, 2147483648) == events(release(-1))[1] < Q(1, 4)
    a, b = 3*q/4, q/4
    d = Q(1, 4)
    interior = release(-d)
    s, t, j, g = events(interior)
    v = events(release(1, d))[0]
    for sign, bias in product((-1, 1), (-d, d)):
        expected = (v, 0, 0, 0) if sign > 0 else (0, v, 0, 0)
        assert events(release(sign, bias)) == expected

    def det(p, r):
        return p[0]*r[1] - p[1]*r[0]

    u, w, target = (v-s, -t), (-s, v-t), (a-s, b-t)
    x, y = det(target, w)/det(u, w), det(u, target)/det(u, w)
    l = 1-x-y
    assert min(l, x, y) > 0 and l*s+x*v == a and l*t+y*v == b
    gain = -l*d + x-y
    assert Q("-0.02735") < gain < Q("-0.02734")
    h = l*j
    assert 0 < h < min(a, b)

    # Sum the squared differences of correlation powers to infinity directly.
    var = a*b*(1-a)*(1-b)
    c0, c1 = -a*b, h-a*b
    r0, r1, z = c0*c0/var, c1*c1/var, c0*c1/var
    direct = (r0/(1-r0) + r1/(1-r1) - 2*z/(1-z))/4
    r = max(r0, r1)
    bound = h*h*(1+r)/(4*var*(1-r)**3)
    assert r < 1 and 0 < direct <= bound < Q("0.001322")**2
    print("s+, s-, joint, flag probability per interior market", *map(float, (s, t, j, g)))
    print("weights, gain, alternative intersection, alternative flag per market",
          *map(float, (l, x, y, gain, h, l*g)))
    print("TV bounds by series and derivative", sqrt(direct), sqrt(bound))
    assert Q(1, 20) + Q("0.001322") < Q("0.052")
    return interior, dict(n=N, B=B, k=K, alpha=0.05, target=0.5, other_target=gain,
                          positive_upper_without_flag=Q("0.052"),
                          dominant_mass=l, biased_positive=x, biased_negative=y,
                          q=q, biased_tail=v, plus_rate=a, minus_rate=b, joint_rate_alt=h,
                          rho0=float(c0)/sqrt(var), rho1=float(c1)/sqrt(var), tv_bound=sqrt(bound))


def cdf(p, k):
    """Direct partial binomial expansion with a common denominator."""
    a, b = p.numerator, p.denominator-p.numerator
    num = sum(comb(B, i)*a**i*b**(k-i) for i in range(k+1))
    return Q(b**(B-k)*num, p.denominator**B)


def power(q, k, limit):
    size, next_size = cdf(q/2, limit), cdf(q/2, limit+1)
    assert size <= Q(1, 40) < next_size
    miss, conflict = 1-cdf(q/4, limit), cdf(3*q/4, limit)
    print("k, cutoff, size, next size, miss, conflict upper bound", k, limit,
          *map(float, (size, next_size, miss, conflict)))
    if k == 1:
        assert miss+conflict < Q("1.41e-40")
        return dict(nonzero_q=q, nonzero_cutoff=limit, nonzero_failure_upper=miss+conflict)
    assert 1-miss-conflict > Q("0.99492")
    return dict(cutoff=limit, size_each=size, correct_lower=1-miss-conflict)


def interval(m, p, f, q, bits=12):
    """Outward dyadic enclosure at the example's B and level 0.05."""
    if f:
        return -1, 1

    def upper(count):
        lo, hi = Q(0), Q(1)
        for _ in range(bits):
            mid = (lo+hi)/2
            if cdf(min(q, Q(1, 4))*mid, count) <= Q(1, 40):
                hi = mid
            else:
                lo = mid
        return hi

    left, right = 1-2*upper(m), 2*upper(p)-1
    return (left, right) if left <= right else (-1, 1)


def balanced_checks():
    """Check both linear minorants at every balanced conditional cell through n=32."""
    def nonzero(j):
        return Q(1) if j % 2 else 1-Q(comb(j, j//2), 2**j)

    cells = 0
    for n in range(1, N+1):
        even = n + n % 2
        for j in range(n+1):
            assert nonzero(j) >= j*nonzero(even)/even
        for k in range(1, n+1):
            def tail(j):
                return Q(sum(comb(j, i) for i in range(j+1) if abs(2*i-j) >= k), 2**j)

            scale = min(Q(1, 4), tail(n))
            for j in range(n+1):
                event = tail(j) + (nonzero(j)-tail(j))*nonzero(n-j)
                assert event >= scale*j/n
                cells += 1
    print("balanced conditional cells", cells)


def implementation(interior, expected, q1):
    """Cross-check the frozen output and action boundaries on feasible streams."""
    import flag
    import tail

    saved = json.loads(Path(__file__).with_name("flag.json").read_text())
    for report in (saved, flag.example()):
        for key, val in expected.items():
            assert isclose(report[key], float(val), rel_tol=1e-14), key

    assert len(interior) == (N+1)**2
    states = set()
    for a, b in interior:
        summary = flag.retain([(a+b, a-b)], K)
        states.add(summary[:3])
        assert summary == (int(abs(b) >= K), int(abs(a) >= K), bool(a*b), 1)
    assert len(states) == 7
    for m, p, f in product((42, 43), (42, 43), (False, True)):
        stream = [(K, -K)]*m + [(K, K)]*p + [(2, 0) if f else (0, 0)] + [(0, 0)]*(B-m-p-1)
        summary = flag.retain(iter(stream), K)
        assert summary == (m, p, f, B)
        assert flag.decide(N, K, summary) == (0 if f else p-m)
    for j in range(N+1):
        assert tail.lower(N, 1, Q(j, N)) == q1*j/N
    for m, p in product((408, 409), repeat=2):
        assert tail.classify(m, p, B, N, 1) == p-m
    # A direct single-price decision can survive an empty interval.
    q = expected["q"]
    assert max(cdf(q/4, 0), cdf(3*q/4, 43)) < Q(1, 40)
    stream = [(K, K)]*43 + [(0, 0)]*(B-43)
    assert flag.decide(N, K, flag.retain(stream, K)) == 1
    assert interval(0, 43, False, q) == interval(28, 85, True, q) == (-1, 1)
    left, right = interval(28, 85, False, q)
    assert 0 < left < Q(1, 2) < right < 1
    print("outward 12-bit interval for 28, 85, no flag", left, right)
    print("single reports, distinct states, decision streams", len(interior), len(states), 13)

    # Work from bit strings, including unused codewords.
    accepted = 0
    for code in range(2**21):
        bits = format(code, "021b")
        try:
            m, p, f, size = flag.unpack(bits, B)
        except ValueError:
            continue
        assert size == B and 0 <= min(m, p) <= max(m, p) <= B and (f or m+p <= B)
        assert flag.pack((m, p, f, size)) == bits
        accepted += 1
    assert accepted == (B+1)**2+(B+1)*(B+2)//2
    print("accepted, unused 21-bit words", accepted, 2**21-accepted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    interior, expected = competitor()
    expected.update(power(expected["q"], K, 42))
    q1 = events(release(1), 1)[0]
    assert q1 == 1-Q(comb(N, N//2), 2**N)
    expected.update(power(q1, 1, 408))
    triangular = (B+1)*(B+2)//2
    expected.update(separate_counter_bits=2*B.bit_length(), only_decisions_bound=triangular.bit_length(),
                    packed_bound=((B+1)**2+triangular-1).bit_length())
    assert (triangular.bit_length(), expected["packed_bound"]) == (20, 21)
    balanced_checks()
    implementation(interior, expected, q1)
