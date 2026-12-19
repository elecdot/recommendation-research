"""Independent exact jet audit using raw exponential derivatives, with repetitions."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, gcd


# Each monomial occupies at most 15 hexadecimal digits with one edge multiplicity
# per digit. Weight at most 10 ensures that multiplying never carries.
def moments(edges, limit, scale):
    fac = {}
    num = {}

    def walk(start, degree, code, label, coef, denom):
        fac[code] = denom
        num.setdefault(label, {}).setdefault(degree, {})[code] = coef
        for e in range(start, len(edges)):
            item = edges[e]
            weight = 1 if item == 1 else 2
            if degree + weight <= limit:
                unit = 1 << (4*e)
                mult = 1 + (code // unit) % 16
                walk(e, degree+weight, code+unit, label ^ item, coef*scale, denom*mult)

    walk(0, 0, 0, 0, 1, 1)
    return fac, num


def accumulate(row, x, y, fac, sign):
    """Exponential series multiplication by the multi-index product rule."""
    for i, a in x.items():
        for j, b in y.items():
            multinomial = fac[i+j] // (fac[i]*fac[j])
            z = row.get(i+j, 0) + sign*a*b*multinomial
            if z:
                row[i+j] = z
            else:
                row.pop(i+j, None)


def normalized(fac, raw, constant, limit, mu):
    F = {k: v.copy() for k,v in raw[0].items() if k}
    for k, v in raw[1].items():
        if mu:
            u = F.setdefault(k, {})
            for code,b in v.items():
                assert not b % constant
                u[code] = (b // constant)*mu
    gen = {}
    for label in sorted(raw):
        if label in (0,1):
            continue
        prev = {}
        for k in range(2,limit+1):
            v = raw[label].get(k,{}).copy()
            for h, sub in F.items():
                if k-h in prev:
                    accumulate(v, prev[k-h], sub, fac, -1)
            if v:
                prev[k] = v
        if prev:
            gen[label] = prev
    return gen


def multiply(u, v, fac, limit):
    ans = {}
    for i, x in u.items():
        for j, y in v.items():
            if i+j<=limit:
                accumulate(ans.setdefault(i+j, {}), x,y,fac,1)
    return {k:v for k,v in ans.items() if v}


def columns(gen, fac, limit, target, fair):
    labels = sorted(gen, key=lambda j:(min(gen[j]),j))

    def products(index, current, boundary, order):
        for z in range(index, len(labels)):
            lab = labels[z]
            if min(current) + min(gen[lab]) > limit:
                break
            result = multiply(current, gen[lab], fac, limit)
            if not result:
                continue
            b = boundary ^ lab
            if (b == target or (not fair and b == target ^ 1)) and not (not order and lab == target):
                yield result
            if min(result) <= limit - 2:
                yield from products(z, result, b, order+1)

    yield from products(0,{0:{0:1}},0,0)


def eliminate(base, col, limit):
    v = {i:a for degree, part in col.items() if degree <= limit for i, a in part.items()}
    while v:
        key = min(v)
        if key not in base:
            base[key] = v
            return 1
        w = base[key]
        if w[key] == v[key]:
            for j,b in w.items():
                c = v.get(j,0)-b
                if c:
                    v[j] = c
                else:
                    v.pop(j,None)
        else:
            c = gcd(w[key],v[key])
            a, b = w[key]//c, v[key]//c
            v = {j:a*v.get(j,0)-b*w.get(j,0) for j in v.keys() | w.keys()
                 if a*v.get(j,0)!=b*w.get(j,0)}
            c = gcd(*v.values())
            if c>1:
                v = {j:b//c for j,b in v.items()}
    return 0


def ranks(d, rate, pivot, limit, star=False, extra=0):
    bits = [1<<i for i in range(d+1)]
    edges = bits + [x|1 for x in bits[1:]]
    rest = [x|y for x,y in combinations(bits[1:],2)]
    edges.extend(rest[:extra] if star else rest)
    mu = 2*rate-1
    fac, raw = moments(edges, limit, mu.denominator)
    gen = normalized(fac, raw, mu.denominator, limit, mu.numerator)
    target = sum(bits[1:]) + int(pivot)
    bases = {limit-1:{},limit:{}}
    count = 0
    for col in columns(gen,fac,limit,target,not mu):
        for r, basis in bases.items():
            eliminate(basis, col, r)
        count += 1
    answer = []
    for r,basis in bases.items():
        before = len(basis)
        eliminate(basis,gen[target],r)
        answer.append((before,len(basis)))
    print("d", d,"rate",rate, "AP" if pivot else "P",
          "star+"+str(extra) if star else "complete", "at",limit,
          "nuisance columns",count, "ranks",answer,flush=True)
    assert answer[0][0]==answer[0][1] and answer[1][0]+1==answer[1][1]
    return answer


# Additional certificates for all pivot means. The unknown is mu=2a-1.
# Project to the S4-invariant sector by summing the raw derivatives on
# each monomial orbit. Invariant P and AP are the last two columns.
BITS = (1, 2, 4, 8, 16)
EDGES = BITS + tuple(b | 1 for b in BITS[1:]) + tuple(x | y for x,y in combinations(BITS[1:],2))


def edge_action():
    group = []
    for perm in permutations(BITS[1:]):
        change = dict(zip(BITS, (1,)+perm))
        image = [sum(change[b] for b in BITS if x & b) for x in EDGES]
        group.append(tuple(EDGES.index(m) for m in image))
    assert len(set(group)) == 24
    return group


PERM = edge_action()


@lru_cache(maxsize=None)
def canonical(x):
    factors = [(e, (x >> (4*e)) & 15) for e in range(len(EDGES)) if (x >> (4*e)) & 15]
    return min(sum(k << (4*p[e]) for e,k in factors) for p in PERM)


def invariant_columns(limit):
    """Clear the normalization at exponent floor(limit/2) to get polynomial entries."""
    fac, raw = moments(EDGES, limit, 1)
    generators = {j:v for j,v in raw.items() if j >= 2}
    power = limit//2
    unit = {0:{0:1}}
    factors = {(0,0):unit}
    for h in range(1,power):
        for i in range(h+1):
            # The coefficient before multiplying by binom(h,i) is N_0^(h-i) N_1^i.
            factors[h,i] = multiply(factors[h-1,max(0,i-1)], raw[int(i>0)], fac, limit)

    def clear(x, number):
        exponent = power - number
        poly = []
        for i in range(exponent+1):
            part = multiply(x, factors[exponent,i], fac, limit)
            sums = {}
            for row in part.values():
                for code, a in row.items():
                    key = canonical(code)
                    sums[key] = sums.get(key,0) + comb(exponent,i)*a
            poly.append(sums)
        return poly

    labels = sorted(generators, key=lambda j: (min(generators[j]),j))

    def walk(index, current, label, order):
        for h in range(index,len(labels)):
            j = labels[h]
            if min(current)+min(generators[j]) > limit:
                break
            prod = multiply(current,generators[j],fac,limit)
            if not prod:
                continue
            if order >= 1 and label ^ j in (30,31):
                yield clear(prod,order+1)
            if min(prod) <= limit-2:
                yield from walk(h,prod,label ^ j,order+1)

    cols = []
    for col in walk(0,unit,0,0):
        if col not in cols:
            cols.append(col)
    return cols + [clear(generators[30],1), clear(generators[31],1)]


def evaluate(cols, mu):
    vals = []
    for col in cols:
        s = {}
        for i,part in enumerate(col):
            for key,x in part.items():
                s[key] = s.get(key,0) + x*mu**i
        vals.append({k:v for k,v in s.items() if v})
    return vals


def pivots(matrix):
    basis, selected = {}, []
    for j,col in enumerate(matrix):
        if eliminate(basis,{0:col},0):
            selected.append(j)
    return list(basis), selected


def determinant(matrix, rows, cols):
    """Fraction-free elimination, including exact checks on every division."""
    mat = [[matrix[j].get(i,0) for j in cols] for i in rows]
    sign = pivot = 1
    n = len(cols)
    assert len(rows) == n
    for k in range(n-1):
        if not mat[k][k]:
            r = next((i for i in range(k+1,n) if mat[i][k]),None)
            if r is None:
                return 0
            mat[k],mat[r] = mat[r],mat[k]
            sign *= -1
        for i in range(k+1,n):
            for j in range(k+1,n):
                x = mat[k][k]*mat[i][j] - mat[i][k]*mat[k][j]
                assert not x % pivot
                mat[i][j] = x//pivot
        pivot = mat[k][k]
    return sign*mat[-1][-1]


def uniform_ranks():
    # A nonlinear column has degree at most floor(R/2)-2 in mu.
    # The two linear columns have degree at most floor(R/2)-1.
    # Each rank upper bound follows by testing *all* minors of one larger
    # size for vanishing via exact ranks on more nodes than their degrees.
    for limit, dimensions, degree in [
        (7, (12,16),14), (8, (31,40),58), (9, (50,58),86), (10,(107,151),264)
    ]:
        cols = invariant_columns(limit)
        ns = len({x for col in cols for d in col for x in d})
        assert (ns,len(cols)) == dimensions
        assert all(len(c)-1 <= limit//2-2 for c in cols[:-2])
        assert all(len(c)-1 <= limit//2-1 for c in cols[-2:])
        selected_rows, selected_cols = pivots(evaluate(cols,2 if limit == 9 else 0))
        for mu in range(degree+1):
            mat = evaluate(cols, mu)
            if limit == 7:
                assert len(pivots(mat)[0]) <= 11
                assert max(selected_cols) < len(mat)-2
                assert determinant(mat,selected_rows,selected_cols) == 2
            if limit == 8:
                assert len(pivots(mat[:-2])[0]) <= 26
                assert len(pivots(mat)[0]) <= 27
                assert selected_cols[-1] == len(mat)-1 and selected_cols[-2] < len(mat)-2
                assert determinant(mat,selected_rows[:-1],selected_cols[:-1]) == 1536
                det_ap = determinant(mat,selected_rows,selected_cols)
                det_p = determinant(mat,selected_rows,selected_cols[:-1]+[-2])
                assert det_ap == 9216*(mu**2-1)
                assert det_p == -mu*det_ap
            if limit == 9:
                assert len(pivots(mat[:-2])[0]) <= 40
                assert selected_cols[-2:] == [len(mat)-2,len(mat)-1]
                det = determinant(mat,selected_rows,selected_cols)
                assert det == -1528823808*mu*(mu**2-1)**4
                if mu == 0:
                    assert len(pivots(mat[:-2])[0]) == 40
                    assert len(pivots(mat[:-1])[0]) == 40
                    assert len(pivots(mat)[0]) == 41
            if limit == 10:
                assert len(pivots(mat[:-2])[0]) <= 87
                if mu == 0:
                    assert len(pivots(mat[:-2])[0]) == 87
                    assert len(pivots(mat)[0]) == 89
                    assert selected_cols[-2:] == [len(mat)-2,len(mat)-1]
                    det = determinant(mat, selected_rows, selected_cols)
                    assert det == -8470099685326704036789878784
        assert len(selected_cols) == {7:11,8:27,9:42,10:89}[limit]
        print("R",limit, "symmetric dimensions",dimensions,"all minors certified on", degree+1, "nodes")


def main():
    fair = Fraction(1,2)
    skew = Fraction(2,3)
    for a in (fair,skew):
        for pivot in (False, True):
            ranks(3,a,pivot,7)
            ranks(3,a,pivot,7,star=True,extra=1)
            ranks(3,a,pivot,8,star=True)
    assert ranks(4,fair,False,10)==[(156,156),(494,495)]
    assert ranks(4,fair,True,8)==[(31,31),(78,79)]
    for pivot in (False,True):
        assert ranks(4,skew,pivot,9)==[(191,191),(310,311)]
    uniform_ranks()


if __name__ == "__main__":
    main()
