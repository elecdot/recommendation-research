"""Independent checks of saved results. No project imports or survey records."""

import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, groupby, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 256
FEES = (0, 1, 4, 12)
COUNTS = (1, 2, 4, 8, 16, 32, 225)
CASES = [(i, q, j + 2 * math.isqrt(q)) for i, j in enumerate(FEES)
         for q in (16, 64, 144, 256) if j + 2 * math.isqrt(q) <= q]
# LP candidates from limits.py. Everything below checks them without an LP.
DUAL = ((9969431729, 2030549024), (9689839738, 2778476334),
        (9977122095, 2030993502), (10000893904, 2036749652))
MASS = 512**N
DEN = 320 * 4096
BIN = [[math.comb(n, k) for k in range(n + 1)] for n in range(N + 1)]


def highest_fee(s):
    """The decoder buys iff the stored bit is 1 and j <= highest_fee(S)."""
    if s <= 7:
        return 0
    if s <= 10 or s in (15, 16, 22, 23, 28, 30):
        return 1
    if s >= 39 or s in (33, 35, 37):
        return 12
    return 4


def bit_numerator(s, h):
    """Send 1 iff a uniform integer in range(320 * 10**9) is below this count."""
    d = max(32, math.isqrt(max(0, 256*h - s*s - 1)) + 1)
    return 962034799 * max(0, min(320, 320*(s-highest_fee(s)) + 160 - 33*d))


def records(file, columns):
    with (HERE / file).open() as stream:
        rows = list(csv.DictReader(stream))
    keyed = {tuple(int(r[c]) for c in columns): r for r in rows}
    assert len(rows) == len(keyed)
    return keyed


def nearest_grid(m):
    if m == 1:
        return (256,)
    if m == 225:
        return tuple(range(32, 257))
    # Count the half-integer boundaries crossed, using integer powers only.
    return tuple(32 + sum((2*d+1)**(m-1) < 64**(m-1) * 8**k for d in range(32, 256))
                 for k in range(m))


def quantizers():
    grids = [nearest_grid(m) for m in COUNTS]
    for r in range(32, 257):
        options = []
        for grid in grids:
            hi = min(d for d in grid if d >= r)
            if hi == r or len(grid) == 1:
                options.append(((hi, 4096),))
                continue
            lo = max(d for d in grid if d < r)
            w, rem = divmod(4096 * (hi - r), hi - lo)
            w += 2*rem > hi-lo or (2*rem == hi-lo and w % 2)
            options.append(((lo, w), (hi, 4096-w)))
        yield options


def raw_rules():
    levels = list(quantizers())
    rules = {}
    for h in range(N + 1):
        for a in range(h + 1):
            b, s = h - a, 2*a - h
            v = 256*h - s*s
            d = math.isqrt(v)
            r = max(32, d + (d*d < v))
            rows = []
            for j in FEES:
                def action(x):
                    return min(320, max(0, 320*(s-j) + 160 - 33*x))

                row = [sum(w*action(x) for x, w in options) for options in levels[r-32]]
                if rows:
                    assert all(y <= x for x, y in zip(rows[-1], row))
                if a:
                    assert all(y >= x for x, y in zip(rules[a-1, b+1][len(rows)], row))
                rows.append(row)
            rules[a, b] = rows
    return rules


def max_ordinate(b, depth=4):
    """Closed binomial formula for halves, with endpoint pruning."""
    if not depth or max(b) in (b[0], b[-1]):
        return max(b) << (N * depth)

    def half(values):
        return [sum(v*w for v, w in zip(values, weights)) << (N-k)
                for k, weights in enumerate(BIN)]

    # Orientation can be reversed when taking a maximum.
    return max(max_ordinate(half(x), depth-1) for x in (b, b[::-1]))


def envelope(rules, i, j, m):
    """Compute the entire boundary polynomial by Horner in the plus count."""
    f = []
    for a in range(N, -1, -1):
        # Multiply by 2j + (256+j)x and add the row indexed by a.
        f = [2*j*v + (256+j)*w for v, w in zip(f + [0], [0] + f)]
        factor = BIN[N][a] * (256-j)**(N-a)
        for b in range(N-a+1):
            f[b] += (rules[a, b][i][m] * factor * BIN[N-a][b]) << (N-a-b)
    # Low-q segment, Horner in the zero count. The action need not
    # increase along the all-positive diagonal when h changes.
    g = []
    for a in range(N+1):
        g = [512*v + (512-2*j)*w for v, w in zip(g+[0], [0]+g)]
        g[-1] += rules[a, 0][i][m] * BIN[N][a] * (2*j)**a
    assert g[-1] == f[0]
    maxima = []
    for coefficients in (f, g):
        b = []
        for v, w in zip(coefficients, BIN[N], strict=True):
            q, rem = divmod(v, w)
            assert rem == 0
            b.append(q)
        maxima.append(max_ordinate(b))
    return F(max(maxima), (MASS * DEN) << (4*N))


def distribution(q, mu):
    """Enumerate (wins, losses) by the multinomial formula."""
    x, y, z = [[v**k for k in range(N+1)] for v in (q+mu, q-mu, 512-2*q)]
    total = 0
    for a in range(N+1):
        row = BIN[N][a] * x[a]
        for b in range(N-a+1):
            mass = row * BIN[N-a][b] * y[b] * z[N-a-b]
            total += mass
            if mass:
                yield a, b, mass
    assert total == MASS


def finite():
    assert len(CASES) == 15
    grids = records("finite.csv", ("j", "q", "mu", "m"))
    prefix = records("prefixes.csv", ("j", "q", "mu", "m"))
    rules = raw_rules()
    bound = [[envelope(rules, i, j, m) for m in range(len(COUNTS))]
             for i, j in enumerate(FEES)]
    assert max(row[-1] for row in bound) < F("0.051973171874")
    assert F("0.051973171874") * F("0.962034799") < F("0.05")
    retain = [min(F(1), F(1, 20)/max(b)) for b in zip(*bound)]
    print("retention", *map(float, retain))
    # For each fee, signed weights over the public net totals.
    upper = F()
    residual = [[0]*(2*N+1) for _ in FEES]
    for i, (j, multipliers) in enumerate(zip(FEES, DUAL, strict=True)):
        for q, lam in zip((255, 256), multipliers, strict=True):
            assert lam >= 0
            upper += F(lam, 20 * 10**9)
            for a, b, mass in distribution(q, j):
                residual[i][a-b+N] -= lam * mass

    # Each entry is the expected full-grid buy weight at all four prices,
    # stratified by S, under one specific alternative.
    values = []
    totals = [F() for _ in COUNTS]
    for i, q, mu in CASES:
        trace = [[0]*5 for _ in range(2*N+1)]
        score = [0]*len(COUNTS)
        for a, b, mass in distribution(q, mu):
            residual[i][a-b+N] += 10**9 * mass
            for k, rule in enumerate(rules[a, b]):
                trace[a-b+N][k] += rule[-1]*mass
            for m, w in enumerate(rules[a, b][i]):
                score[m] += mass*w
        values.append(trace)
        for m, count in enumerate(COUNTS):
            row = grids.pop((FEES[i], q, mu, count))
            size = bound[i][m]*retain[m]
            assert size <= F(1, 20) and int(row["n"]) == N
            power = retain[m]*F(score[m], MASS*DEN)
            totals[m] += power
            h = (mu-FEES[i])/math.sqrt(q-mu*mu/N)
            for col, x in dict(retain=retain[m], raw_bound=bound[i][m],
                               size_bound=size, power=power, h=h).items():
                assert row[col] == format(float(x), ".11g")
    assert not grids
    print("grid means", *(float(x/15) for x in totals))
    # A feasible null lower-bounds the actual raw size, independently of
    # subdivision quality. Thinning alone cannot rescue this two-level rule.
    witness = F(sum(w*rules[a, b][0][1] for a, b, w in distribution(32, 0)), MASS*DEN)
    max_keep = F(1, 20)/witness
    two_level_limit = totals[1]*max_keep/(15*retain[1])
    assert witness > F(".20618") and two_level_limit < F(".154") < totals[0]/15
    print("two-level null, max keep, power upper", float(witness), float(max_keep),
          float(two_level_limit))
    upper += F(sum(max(0, w) for row in residual for w in row), 10**9 * MASS)
    upper /= len(CASES)
    print("net upper", float(upper))
    assert upper < F("0.31027921")
    for m in range(1, 6):
        plans = list(combinations(range(4), m-1))
        powers = [0]*len(CASES)
        schedule = []
        for index in range(2*N+1):
            def utility(plan):
                return [trace[index][min(k for k in (*plan, 4) if k >= i)]
                        for (i, _, _), trace in zip(CASES, values)]

            winner = max(plans, key=lambda p: sum(utility(p)))
            schedule.append(winner)
            powers = [x+y for x, y in zip(powers, utility(winner))]
        powers = [retain[-1]*F(w, MASS*DEN) for w in powers]
        for (i, q, mu), power in zip(CASES, powers, strict=True):
            row = prefix.pop((FEES[i], q, mu, m))
            assert row["power"] == format(float(power), ".12g")
            assert row["net_only_bound"] == format(float(upper), ".12g")
        mean = sum(powers)/len(CASES)
        print("prefix", m, float(mean))
        if m == 2:
            simple = F("0.962034799")
            for (a, b), table in rules.items():
                k, = schedule[a-b+N]
                assert highest_fee(a-b) == FEES[k]
                assert bit_numerator(a-b, a+b)*4096 == simple.numerator * table[k][-1]
            assert simple <= retain[-1] and mean*simple/retain[-1] > F("0.53004632")
            print("simple one-bit power", float(mean*simple/retain[-1]))
            print("gap", float(mean-upper))
            print("one-bit schedule (highest fee, run length) from S=1",
                  [(FEES[k], len(list(run))) for (k,), run in groupby(schedule[N+1:])])
    assert not prefix


def normal(precision=100):
    """Integrate the Gaussian series analytically instead of using quadrature."""
    with localcontext() as context:
        context.prec = precision

        def atan_inv(q):
            return sum(D((-1)**k) / ((2*k+1)*q**(2*k+1)) for k in range(80))

        norm = 1 / (32*atan_inv(5) - 8*atan_inv(239)).sqrt()
        terms = 384
        assert F(14 * 98**terms, (2*terms+1)*math.factorial(terms)) < F(1, 10**55)
        coeff = [norm / ((-2)**k * math.factorial(k) * (2*k+1)) for k in range(terms)]
        alpha = D("0.05")

        def cdf(t):
            v = D(0)
            for c in reversed(coeff):
                v = v*t*t + c
            return D("0.5") + t*v

        def root(survival):
            lo, hi = D(1), D(12)
            assert survival(lo) > alpha > survival(hi)
            for _ in range(85):
                mid = (lo + hi)/2
                if survival(mid) < alpha:
                    hi = mid
                else:
                    lo = mid
            return (lo + hi)/2

        z = root(lambda x: cdf(-x))
        beta = cdf(2-z)
        phi = norm * (-((2-z)**2)/2).exp()
        largest = {}
        with (HERE / "normal.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 30
        for row, (ratio, m) in zip(rows, product((8, 80, 800), (2**i for i in range(1, 11)))):
            length = D(ratio).ln()
            width = length / (m-1)
            factor = (width / 2).exp()

            def integral(b, h=0):
                # Change variables to t=b*exp(V), truncate at 14.
                lo, hi = b/factor, min(b*factor, D(14))
                moment = (hi/lo).ln()
                area = moment/2
                base1, base2 = h-lo, h-hi
                u, v = D(1), D(1)
                if not h:
                    u, v = base1, base2
                    square1, square2 = u*u, v*v
                    for k, c in enumerate(coeff):
                        area += c*(v-u)/(2*k+1)
                        u *= square1
                        v *= square2
                else:
                    for n in range(1, 2*terms):
                        u *= base1
                        v *= base2
                        moment = h*moment + (v-u)/n
                        if n % 2:
                            area += coeff[n//2]*moment
                return area / width

            b = root(integral)
            power = integral(b, 2)
            loss = beta - power
            limit = z*z * phi * length*length / 12
            values = dict(s=1/D(ratio), m=m, h=2, z=z, beta=beta, b=b,
                          size=integral(b), power=power, loss=loss, scaled=loss*m*m,
                          limit=limit, ratio=loss*m*m/limit)
            assert abs(values["size"]-alpha) < D("1e-23")
            for col, expected in values.items():
                error = abs(expected - D(row[col]))
                largest[col] = max(error, largest.get(col, 0))
                tolerance = {"power": "5e-12", "loss": "5e-12",
                             "scaled": "3e-10", "ratio": "9e-10"}.get(col, "5e-11")
                assert error < D(tolerance)
        print("normal maximum absolute discrepancies", {k: float(v) for k, v in largest.items()})


def gram_det(rows):
    """Bareiss determinant of the integer Gram matrix."""
    a = (rows.astype(object).T @ rows.astype(object)).tolist()
    divisor = 1
    for k in range(len(a)-1):
        assert a[k][k] > 0
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                u, v = divmod(a[i][j]*a[k][k] - a[i][k]*a[k][j], divisor)
                assert not v
                a[i][j] = u
        divisor = a[k][k]
    return a[-1][-1]


def permute(rank):
    pool = list(range(10))
    for n in reversed(range(10)):
        k, rank = divmod(rank, math.factorial(n))
        yield pool.pop(k)


def menu():
    info = json.loads((HERE / "menu.json").read_text())
    names = ["frequency", "training", "raw", "projected", "public"]
    assert info["queries"] == names and info["support_permutations"] == math.factorial(10)
    assert info["seed"] == 316020 and info["synthetic_cubes"] == 1024
    gate = HERE.parents[2] / "artifacts/collaborative-memory/orders/fitted/gate.npz"
    assert hashlib.sha256(gate.read_bytes()).hexdigest() == (
        "474f3744f67b6f6ea2d0d7cafc33d9af94f9ecb555446aca519693e017d0d0af")
    with np.load(gate, allow_pickle=False) as frozen:
        delta = np.stack([frozen[k] - frozen["me6"] for k in names], axis=-1)
    assert np.isin(delta, (-2, 0, 2)).all()
    # Enumerate disjoint edge triples directly in (six-set, edges) order.
    pairs = list(combinations(range(10), 2))
    blocks = sorted((sorted(sum(e, ())), e) for e in combinations(pairs, 3)
                    if len(set(sum(e, ()))) == 6)
    assert len(blocks) == delta.shape[0] == 3150
    block, target = np.where((delta != 0).any(axis=(2, 3)))
    changes = delta[block, target] // 2
    edges = np.array([[pairs.index(e) for e in triple] for _, triple in blocks])[block]
    observed = edges[np.arange(3) != target[:, None]].reshape(-1, 2)
    target = edges[np.arange(len(edges)), target]

    patterns = [(a, b+1, c+2, d+3) for a, b, c, d in combinations(range(6), 4)]
    rng = np.random.default_rng(316020)
    ids = rng.integers(0, math.factorial(10), 1024)
    kinds = rng.integers(0, len(patterns), len(ids))
    permutations = []
    for index, kind in zip(ids, kinds):
        base = list(permute(int(index)))
        for mask in range(16):
            row = base.copy()
            for bit, pos in enumerate(patterns[kind]):
                if (mask >> bit) & 1:
                    row[pos:pos+2] = reversed(row[pos:pos+2])
            permutations.append(row)
    # Direct signed prediction differences, without hit or atom tables.
    all_gains = []
    for batch in np.array_split(permutations, 64):
        pos = np.argsort(batch)
        x = (pos[:, np.array(pairs)[:, 0]] < pos[:, np.array(pairs)[:, 1]]).astype(np.int8)
        context = x[:, observed] @ np.array([2, 1], dtype=np.int8)
        diff = changes[np.arange(len(changes)), context]
        all_gains.append(((2*x[:, target] - 1)[:, :, None]*diff).sum(axis=1))
    gains = np.vstack(all_gains)
    cubes = gains.reshape(1024, 16, 5)
    signs = np.array([(-1)**k.bit_count() for k in range(16)])
    assert not (signs @ cubes).any()
    triples = signs[:8] @ cubes[:, :8, :]
    cross = np.column_stack([signs @ (cubes[:, :, i]*cubes[:, :, j]).T
                             for i, j in combinations_with_replacement(range(5), 2)])
    for label, matrix in (("policy_rank", triples), ("square_rank", cross[:, [0, 5, 9, 12, 14]]),
                          ("product_rank", cross)):
        det = gram_det(matrix)
        assert det > 0 and det % 1009 and info["modulus"] == 1009
        assert matrix.shape[1] == info[label]
        print(label, matrix.shape[1], "Gram determinant mod 1009", det % 1009)
    # A two-point *synthetic* common-law witness, conditional on the five rules.
    first = gains.min(axis=1).argmax()
    second = np.where(((gains+gains[first]) > 0).all(axis=1),
                      np.abs(gains-gains[first]).min(axis=1), 0).argmax()
    assert (gains[first] + gains[second] > 0).all() and (gains[first] - gains[second] >= 25).all()
    for k in (first, second):
        print("synthetic", permutations[k], "gains", gains[k].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-menu", action="store_true", help="omit the private policy file")
    args = parser.parse_args()
    finite()
    normal()
    if not args.skip_menu:
        menu()
