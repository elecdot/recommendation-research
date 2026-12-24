# Independent review of finite saturation

25 December 2026, workspace date. I reviewed the two-action model in [the main paper](audit.tex), [the first finite result](finite.tex), [the preceding independent review](referee-orientation.md) and the 241-line [saturation draft](early-saturation.tex) identified at the end. The calculations below use no external data.

## Verdict

**The claimed first source budget has order $e^2$ for equality with the known-source hidden risk.** I found no counterexample to the proof. Once $M_{d,e}=A_e$, equality persists by nesting the experiments and retaining the same known-source witness. A bound within a constant factor of $A_e$ would leave strict inequality possible at every finite $d$.

I recommend replacing the two-score construction with the shorter argument below. Every $d\ge 8e^2+e$ suffices for $e\ge2$. The same idea gives a positive answer in the other direction. At fixed $d\ge1$, $e=2d$ already suffices for **exact equality with the known-target limit**. These are upper bounds on the first sufficient budgets. The exact first budget in the reverse direction remains open in general.

The substantive question is how soon finite replication loses all marginal value for the **worst hidden mean square**. It does not imply equality of experiments, comparable variances of usable scores, or identical finite-panel error rates. This distinction matters for a paper built around experimental design.

## What I checked in the original argument

* For two actions and binary measurements let $z=u^2$, $w=v^2$, $g=(\sqrt w-\sqrt z)_+^2$, $d=\lfloor t/2\rfloor$ and $e=\lfloor s/2\rfloor$. Equality of the disjoint sign banks implies equality of every moment $z^i w^j$, $0\le i\le d,0\le j\le e$, by distinct-slot products. For the converse an independently reflected pair of signed means in the symmetric submodel kills every odd power. Equality of the rectangular array then matches each complete bank probability by polynomial expansion. Conditional independence of the two components is allowed and gives the adaptive simulation even if the second component is revealed selectively. Only this least favorable submodel needs those reflections. The upper bound needs access to disjoint draws. Mandatory pairing with arbitrary within-draw dependence can change the information available at a given exact cap.
* With one channel revealed, equality includes its law and the conditional moments of the other channel almost surely. Multiply distinct-slot products by arbitrary bounded functions of the revealed channel. There are finitely many moments, so a single full-measure set suffices. This justifies the conditional polynomial even with coefficients diverging as $z\downarrow0$. Under validity $z=0$ forces $w=0$, also forced on the matched side once $e\ge1$. For the reverse direction $w=1$ forces $z=1$ once $d\ge1$. At $e=0$ or $d=0$ one can hide risk one with the other channel known. The limits are worst cases over values of the revealed channel.
* In lines 36–79 the map $a=\cosh^2 x$ gives $2a-1=\cosh(2x)$, hence $Q_m(a)=\cosh^2(mx)$. The signed evaluation weights for extrapolation past the right endpoint have alternating signs beginning with positive at that endpoint. The positive sum is exactly $Q_m$ at the exterior point, since the rescaled extrema have values alternating between one and zero. The alternative therefore places mass $1/Q_m$ there. All its other nodes have zero loss. The source obstruction at fixed target requires no tuning with $N$.
* In lines 95–150 the normalized character is $B_L=U_L/(L+1)$ for the second-kind Chebyshev polynomial $U_L$. The trace expansion pairs opposite frequencies. The cosine coefficient at zero is the unpaired term, and each other coefficient includes both signs. Expanding $z^k(\cos\theta-1)^k$ gives no frequency above $k$, so the $j$th coefficient is divisible by $z^j$. Direct differentiation gives $h=zL(L+2)/3$ and
  $$
  \mathbb E J^4=h+z^2(L-1)L(L+2)(L+3)/5\le h+9h^2/5.
  $$
  Apply Cauchy–Schwarz to $\min(J,e)$ and $J^2/\min(J,e)$, assigning zero at zero. The resulting lower bound is $h/(1+e^{-2}+9h/(5e^2))$. In particular, capping before taking the second moment is justified.
* In lines 152–166 the individual highest denominator is $z^{\min(j,e)}$, cancelled by the corresponding weight. The polynomial limit at zero is finite even off the valid triangle. If $A_e\ge c_A/e^4$ and the lemma constant is $c_L$, choose $c_A c_L C_0^2\ge1$ and $c_0\le c_A c_L$. These two independent inequalities cover both branches of the minimum.
* In lines 168–221 the derivative of $\log B$ is correct. A quantitative argument appears below. The squared sine ratio equals $(1-T_{J_0}(1-2z))/(2J_0^2z)$ and has degree $J_0-1$. The contact factor has a double zero. The binomial probability is divisible by $z^e$ and its missing mass is at most $2eR/(e+1)$. The full source degree is bounded by $L+2e(J_0+1)$ including the product with $P_0$. The target degree stays $e$. These degree counts and the zero-denominator limit are important for exact matching.
* In lines 224–241 the convex hull of count laws with their losses is compact in fixed finite dimension. Matching sign-count laws amounts to matching bank laws by exchangeability within the banks. A projected intersection therefore gives a hidden pair attainable in the symmetric submodel. A separating score works on heterogeneous rosters by independence and bounded range. Conditioning the alternative prior on a roster risk above a **strictly smaller** threshold costs $o(1)$ by the law of large numbers. At the boundary no such conditioning argument is needed to prove convergence of the separation infima. Empty alternatives can be handled directly.

### A necessary contact condition

Write $a$ for the revealed squared-coordinate parameter and $b$ for the other, with validity $b\le a$. In the forward direction these are $z,w$. In the reverse direction use $1-w,1-z$. Let $a_*$ be the optimizing revealed value, $m$ the degree in $b$, and $P$ any normalized polynomial certificate attaining the oracle value. On the valid triangle it lies in $[0,1]$ and everywhere it majorizes the loss divided by the oracle value. The equality witness forces the values of $P(a_*,b)$ to alternate between one and zero at all $m+1$ Chebyshev nodes. Both expectation inequalities must be equalities and each weight is nonzero. Therefore
$$
 P(a_*,b)=Q_m(b/a_*),\qquad
 P_a(a_*,b)=-\frac{b}{a_*^2}Q'_m(b/a_*).
$$
For the second identity differentiate along $b=a y_j$, with $y_j$ a node on $[0,1]$. Each path stays valid on a neighborhood of the interior $a_*$. Its value at $a_*$ is a maximum or a minimum, so $P_a+y_jP_b=0$. Interpolating in $b$ proves the identity, including the moving endpoint $b=a$. Both the original construction and the replacements below pass this test.

For completeness a polynomial certificate exists at the optimum of the hidden-value problem. Take the compact convex set of differences of the two rectangular moment vectors (alternative minus valid), together with the alternative risk. Strictly separate $(0,M_{d,e}+\epsilon)$ from it. The last normal coordinate is positive since $(0,M_{d,e})$ belongs to the set. After rescaling and adding a constant to the separating polynomial, this gives $p\ge g$ on the square and $p\le M_{d,e}+\epsilon$ on the valid triangle. Indeed if the separator has the form $g(x)-h(x)+h(y)\le M_{d,e}+\epsilon$ for arbitrary $x$ and valid $y$, use $p=h-\max_{y\text{ valid}}h(y)+M_{d,e}+\epsilon$. The sup norm on the valid triangle is a norm on the finite-dimensional polynomial space since that triangle has interior. The coefficients are uniformly bounded, so a subsequence gives the certificate at equality. Divide by the optimum to normalize.

## A shorter forward proof with an explicit budget

Here $m=e\ge2$, $a=z$, $b=w$, $r=z_e$, $Z(x)=\operatorname{sech}^2 x$ and $B(x)=(1-\operatorname{sech}x)^2\operatorname{sech}^2(mx)$. Keep the draft's $A_m=\max B$ and $Q_m(y)=(1+T_m(2y-1))/2$. Put
$$
 J=8m,\qquad
 F_J(a)=\left(\frac{\sin(J\arcsin\sqrt a)}{J\sqrt a}\right)^2,\qquad
 R(a)=(1-a/r)^2 F_J(a),\qquad
 p(a)=\frac{1-R(a)}a .
$$
Use continuous values at zero. The one polynomial needed is
$$
 \boxed{P(a,b)=Q_m\big(1+(b-a)p(a)\big).}
$$
Its degrees are at most $m(J+1),m$ since $R(0)=1$ and $\deg R\le J+1$. In this proof the argument of $Q_m$ moves toward one, avoiding a denominator in the polynomial itself.

**Bounds on the contact.** The maximizing $x_m$ decreases with $m$ by the displayed log derivative in the draft. Thus $r\ge z_2=4-2\sqrt3$, so $r^{-2}<32/9$. To check $z_2$, maximize $y^2(1-y)/(2-y^2)$ with $y=\operatorname{sech}x$. Its interior maximum is $y=\sqrt3-1$. Also $m^4 A_m\ge16 A_2>3/20$. Indeed $(1-\operatorname{sech}x)/x^2$ decreases, as follows by integrating its numerator's derivative $x[\operatorname{sech}x\tanh(x)/x]$ with decreasing bracket. Evaluate at $x=2x_2/m$. Consequently $0\le R\le1$ on $[0,1]$ since $r\ge1/2$ and $F_J\le1$. For $b\le a$, $1+(b-a)p(a)\in[0,1]$, giving the required null bound.

**Quantitative slack.** For $f=\log B$ and $x>0$,
$$
 f''(x)=-\operatorname{csch}^2(x/2)-2Z(x)-2m^2\operatorname{sech}^2(mx)
 \le -10 Z(x)\le -5|Z'(x)|.
$$
The first inequality uses $(\cosh x)^2\ge4(\cosh x-1)$. Integrate once from $x_m$ and then again, using $|Z'|\le1$ in the second integral, to obtain
$$
 f(x_m)-f(x)\ge (5/2)(Z(x)-r)^2.
$$
Thus $1-B(x)/A_m\ge(1-\exp(-5/2))(Z(x)-r)^2$. For every $a=b'Z(x)$ with $0<b'\le1$, convexity of the square gives
$$
 1-b' B(x)/A_m \ge (9/10)(a-r)^2.
$$

**Near zero.** For $J^2a\le2$ write $\theta=\arcsin\sqrt a$. Then $J\theta\le4/\sqrt7<\pi/2$ for $J\ge4$. Expanding the squared geometric sum gives
$$
 1-F_J(a)=\frac4{J^2}\sum_{k=1}^{J-1}(J-k)\sin^2(k\theta)
 \ge \frac{4(J^2-1)}{3\pi^2}a\ge J^2a/8 .
$$
For $2\le t=J^2a\le8$, $1-F_J(a)\ge1-1/t\ge7t/64$. Hence $p(a)\ge7J^2/64=7m^2$ for $J^2 a\le8$. On violations, $Q_m(1+y)\ge1+m^2y$ for $y\ge0$ by the hyperbolic sine formula. Therefore $A_mP\ge b-a\ge g$ in this region, including $a=0$.

**Away from zero.** For $J^2a\ge8$, $2R(a)\le (8/9)(a-r)^2$ by $F_J\le1/(J^2a)$. On a violation set $b'=a+(1-R)(b-a)$, so $P=Q_m(b'/a)$. The gap in square roots contracts by a factor at least $1-R$, because
$$
 \sqrt{b'}-\sqrt a=\frac{(1-R)(b-a)}{\sqrt{b'}+\sqrt a}\ge(1-R)(\sqrt b-\sqrt a).
$$
For $x=\operatorname{arcosh}\sqrt{b'/a}$, the quantitative slack now gives
$$
 \frac{g}{A_m P}\le\frac{b' B(x)}{A_m(1-R)^2}\le1
$$
since $(1-R)^2\ge1-2R$. This proves exact saturation at $d=8e^2+e$. For $e=1$ use the sharper existing $d=5$ proof in [the finite theorem](finite.tex).

## Reverse direction with the target known

The preceding [orientation review](referee-orientation.md) gives the known-target value
$$
 C_d=\max_{x\ge0}\tanh^2 x\,\operatorname{sech}^2(dx),\quad d\ge1.
$$
For verification take $a=1-w$, $b=1-z$. On $b>a$, $g\le b-a=b\tanh^2 x$ with $x=\operatorname{arcosh}\sqrt{b/a}$. At fixed $a>0$ the polynomial $Q_d(b/a)$ gives the upper bound. The same extrapolation with $b=1$ attains it since $g=1-a$ there. The case $a=0$ was covered above.

Put $w_*=\tanh^2 x_*$ at the maximizing point and $r=1-w_*$. The derivative of half the log objective is $\coth x-\tanh x-d\tanh(dx)$, strictly decreasing. Consequently $w_*\le1/2$ by comparison with $d=1$. Take
$$
 k(w)=\frac{1-2w_*+w}{(1-w_*)^2},\qquad
 P(z,w)=Q_d\big(1+(w-z)k(w)\big).
$$
It has degrees $d,2d$. Since $k\ge0$ and $1-(1-w)k(w)=(w-w_*)^2/r^2$, the argument stays in $[0,1]$ on the valid triangle. For $w>z$, put $y=w-z$. Monotonicity of $k$ and $Q_d$ on the relevant intervals gives
$$
 P(z,w)\ge q(y):=Q_d(1+y k(y)).
$$
This last polynomial is convex on $[0,1]$. The coefficients of $Q_d(1+x)$ are nonnegative, for instance by expanding $\cosh^2(d\operatorname{asinh}\sqrt x)$ as the square of $\sum_j\binom d{2j}(1+x)^{(d-2j)/2}x^j$, whose squared terms all have integer exponents on $1+x$. The polynomial $y k(y)$ has nonnegative coefficients as well.

At $y=w_*$ the value and derivative of $k(y)$ equal those of $1/(1-y)$. Thus $q$ has the same value and derivative as $q_0(y)=Q_d(1/(1-y))$ there. Since $y/q_0(y)$ reaches its interior maximum $C_d$ at $w_*$, the tangent line to $q$ there is $y/C_d$. Convexity yields $C_dP\ge y\ge g$ for all violations. Therefore
$$
 M_{d,e}=C_d\qquad(e\ge2d,\ d\ge1).
$$
For $d=1$, $g\le w(1-z)$ and $w(1-z)\le1/4$ on the valid triangle already give $M_{1,e}=1/4$ for every $e\ge1$. For $d\ge2$, $e=1$ cannot suffice. The necessary contact identities force an affine-in-$a$ certificate to retain an interior Chebyshev extremal value at the same $b$ for all $a$ near $r$. Its derivative in $b$ would change with $a$ because the extremum is simple as a root of $Q'_d$ and $b>0$. This contradicts stationarity at that interior value.

The known-source obstruction $A_e\asymp e^{-4}$ implies a necessary reverse budget of order at least $\sqrt d$, since $C_d\asymp d^{-2}$. I do not have a matching order for the reverse threshold. The complementary known-target obstruction also yields a quantitative forward lower bound. Rescale $x=u/m$ in each oracle expression. Uniformly vanishing tails follow from $\tanh x\le x$ and $1-\operatorname{sech}x\le x^2/2$. Thus
$$
 \liminf_{e\to\infty}\frac{\min\{d:M_{d,e}=A_e\}}{e^2}
 \ge \sqrt{\frac{\max_{u\ge0} u^2\operatorname{sech}^2u}
 {\max_{u\ge0} (u^4/4)\operatorname{sech}^2u}}
 \approx 1.24524 .
$$
The positive maximizers in the numerator and denominator solve $u\tanh u=1$ and $u\tanh u=2$, respectively. Finite numerical comparisons of these two oracles are lower bounds only. For $e=1$ this comparison stops at $d=3$, while the first sufficient $d$ is exactly five.

## Prior work and scope of the contribution

I searched bivariate binomial identification, directional support restrictions in audit experiments, distribution-of-change estimation, testing binomial random effects, one-sided moment matching and the specific shifted Chebyshev Fourier expansion. Four comparisons matter here.

* The positive coefficients in the original low-$z$ argument have an exact prior identification. Set $z=\exp(-t)$. The constant coefficient is $\Lambda_0^L(t)/(L+1)$ and the others are $2\Lambda_j^L(t)/(L+1)$ in the notation of Koepf and Schmersau. They give the expansion, the $z^j$ factor and positivity, with historical attribution to Weinstein. The capped second-moment use is a separate step. [Koepf and Schmersau, Theorems 1 and 2](https://www.mathematik.uni-kassel.de/koepf/Publikationen/KS1997.pdf#page=5), [Corollary 7](https://www.mathematik.uni-kassel.de/koepf/Publikationen/KS1997.pdf#page=10).
* The signed extrapolation law, matching moments and exact exterior mass are already in [Juditsky and Nemirovski, Eqs. (41)–(43)](https://www2.isye.gatech.edu/~nemirovs/AnnStat_Posit_2002.pdf#page=18). The optimization over the revealed value and retention of the exact bound after finite measurement require the additional arguments here.
* Kline and Walters give rectangular moment identification and bounds using the observed count law, including directional probabilities. The current draft optimizes over the count law as well as the two mixing laws. Its introduction to the finite section now makes this distinction. [Kline and Walters, Lemma 1](https://eml.berkeley.edu/~pkline/papers/Kline%20Walters%20RD%20EMA21%20plus%20supp.pdf#page=8), [Eqs. (5)–(6)](https://eml.berkeley.edu/~pkline/papers/Kline%20Walters%20RD%20EMA21%20plus%20supp.pdf#page=9).
* The joint Wasserstein estimation result for two equal counts and testing of a reference mixing distribution or homogeneity are relevant comparators. Neither cited theorem calculates this worst hidden violation with unequal caps and an arbitrary valid mixing law. [Korlakai Vinayak, Kong and Kakade, Proposition 2.1](https://arxiv.org/pdf/1911.12568#page=7), [Kania, Wasserman and Balakrishnan, Sections 3–5](https://arxiv.org/pdf/2504.13977).

I found no result in this search giving the two oracle equalities at finite unknown-channel budgets. This is a bounded search. I would defend exact finite equality as a distinct finding alongside the rate result. Its relevance to actual sampling costs will depend on feasible cap sizes, stability across repeats and the finite-panel gap above the hidden value.

## Independent finite checks

The code below uses only the standard library. The exact checks expand the squared symmetric-tensor matrix elements in the monomial basis and compare them with an independent expansion of $U_L(1-z+z\cos\theta)/(L+1)$. For $L=1,\ldots,24$ all 5,524 polynomial coefficients and 5,508 capped-moment checks passed. At six rational interval lengths and degrees one through three, I compared 108 full sign-count laws across the two directions. The laws agree at $2m$ and $2m+1$ readings and differ at $2m+2$ for every case.

The numerical checks use a deterministic grid including the contact, neighboring floating-point values, endpoints, and powers of two around the transition regions. I checked 915,596 pairs on **each** triangle for the new forward polynomial ($2\le m\le32$) and 714,604 on each for the reverse one ($1\le m\le32$). The reverse check uses the stronger loss $b-a$. The greatest computed ratios of loss to certified bound were $1+5.1\cdot10^{-14}$ and $1+1.0\cdot10^{-15}$. The tolerance was $10^{-10}$. The $m=1$ oracle uses its exact binary fraction to avoid an artificial negative at the endpoint from rounding. These checks supplement the continuum proof.

| $e$ | $z_e$ | $A_e$ | Smallest $d$ with $C_d\le A_e$, numerical |
|---|---:|---:|---:|
| 1 | .250000000 | .0625 | 3 |
| 2 | .535898385 | .009618943233 | 7 |
| 3 | .705483977 | .002535845902 | 14 |
| 4 | .802970571 | .0009100149415 | 22 |
| 5 | .861273527 | .0003977989165 | 34 |
| 10 | .959725692 | .00002735932251 | 127 |
| 20 | .989492614 | .00000175480713 | 501 |
| 100 | .999573693 | .000000002831596927 | 12455 |

The first inspected working tree had HEAD `6e66108bc556e4560499db1f0969c4ade5101444`. The new draft was outside the index. The initial files and replay have the following SHA-256 digests. The later change to the finite section's Kline and Walters paragraph was also checked. This is a deterministic mathematical replay under CPython 3.12.16 without training or data splits.

~~~text
8d811bca955c24faf8bdbf13cd7e30456ea9f4565498a09963d300b059cfb4b9  audit.tex
251cb7404d887f36f3070488d0a2fddb48081cd95fef577e81044b02f01b4759  finite.tex
0ec294efdbc0edc6655ec53567a6c4eced9c7ad330ce763fe9afbcf23ed45cf4  saturation.tex
2c4f99c3034431b9105046ee8a48dca305aac27d43ff7ed6885ac49c9ca20e78  referee-orientation.md
fbc425c3b20878cf3a87415e85d8bb7f6d1706337cb3c98e0dfe5e79531dab9f  uv.lock
874f55bb50913296562fc961b456fb68178993fdf41fb5814d75fef13a9b907b  embedded Python replay
~~~

<details>
<summary>Replay from the repository root</summary>

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
report=agents/before-learning/surrogates/referee-saturation.md
awk '/^~~~python$/ {emit=1; next} /^~~~$/ {emit=0} emit' "$report" |
  taskset -c 0,1 uv run --locked --offline python -W error -
~~~

~~~python
from fractions import Fraction as F
from math import (asinh, asin, comb, cosh, exp, factorial, nextafter, prod, sin,
                  sinh, sqrt, tanh)
import sys


def weights(n):
    # Compare the squared symmetric-tensor matrix entries with the
    # direct monomial expansion of U_n(1-z+z*cos(t))/(n+1).
    den = factorial(n)
    c = [[0] * (n + 1) for _ in range(n + 1)]
    for a in range(n + 1):
        for b in range(n + 1):
            coeffs = [(i, (-1)**(b-i) * comb(b, i) * comb(n-b, a-i))
                      for i in range(max(a+b-n, 0), min(a, b)+1)]
            factor = den * comb(n, b) // comb(n, a)
            for i, x in coeffs:
                for j, y in coeffs:
                    c[abs(a-b)][a+b-i-j] += factor*x*y
    mono = []
    for j in range(n+1):
        row = [sum(c[j][r] * comb(n-r, k-r) * (-1)**(k-r)
                   for r in range(k+1)) for k in range(n+1)]
        assert row == [0 if k < j else
                       den*(1+(j>0))*(-1)**(k-j)*comb(n+k+1, 2*k+1)*comb(2*k, k-j)
                       for k in range(n+1)]
        mono.append(row)
    for k in range(n+1):
        moments = [F(sum(j**m*row[k] for j, row in enumerate(mono)), den*(n+1))
                   for m in (0, 2, 4)]
        h = F(n*(n+2), 3) if k == 1 else 0
        h4 = F((n-1)*n*(n+2)*(n+3), 5) if k == 2 else 0
        assert moments == [int(k == 0), h, h+h4]
    for r in range(17):
        z = F(r, 16)
        p = [F(sum(x*z**k for k, x in enumerate(row)), den*(n+1)) for row in mono]
        assert min(p) >= 0 and sum(p) == 1
        h = z*n*(n+2)/3
        for m in range(1, n+2):
            cap = sum(x*min(m, j)**2 for j, x in enumerate(p))
            assert cap*(1 + F(1, m*m) + F(9, 5)*h/(m*m)) >= h
    return (n+1)**2, 17*(n+1)


def count(t, k, z):
    return F(comb(t, k), 2**t)*sum(
        comb(k, i)*comb(t-k, j)*(-1)**j*z**((i+j)//2)
        for i in range(k+1) for j in range(t-k+1) if (i+j)%2 == 0)


def witness(m, a, reflected):
    nodes = [[1, 0], [1, F(1, 2), 0], [1, F(3, 4), F(1, 4), 0]][m-1]
    u = [x*a for x in nodes]
    b = [prod((1-y)/(x-y) for y in u if y != x) for x in u]
    assert all((-1)**i*c > 0 for i,c in enumerate(b))
    h, k = F(1), 2/a-1
    for _ in range(m):
        h, k = k, 2*(2/a-1)*k-h
    norm = (1+h)/2
    assert sum(b[::2]) == norm and 1-sum(b[1::2]) == norm
    tr = lambda x: 1-x if reflected else x
    for t in range(2*m, 2*m+3):
        diff = [sum(c*count(t,j,tr(x)) for x,c in zip(u,b)) - count(t,j,tr(F(1)))
                for j in range(t+1)]
        assert (max(map(abs,diff)) == 0) == (t < 2*m+2)


def optimum(m, reflected):
    if m == 1:
        return (0.5, 0.25) if reflected else (0.25, 0.0625)
    lo, hi = 0., 3.
    for _ in range(85):
        u = (lo+hi)/2
        x = u/m
        if 1/tanh(x if reflected else x/2) - tanh(x) > m*tanh(u):
            lo = u
        else:
            hi = u
    x = hi/m
    a = 1/cosh(x)**2
    gain = tanh(x) if reflected else 2*sinh(x/2)**2/cosh(x)
    return a, (gain/cosh(hi))**2


def gate(a, star, J):
    if a == 0:
        return (J*J-1)/3 + 2/star
    theta = asin(sqrt(a))
    if a*J*J < 1e-5:
        delta = 4*sum((J-k)*sin(k*theta)**2 for k in range(1, J))/J**2
    else:
        delta = 1-(sin(J*theta)/(J*sqrt(a)))**2
    return (delta+(1-delta)*a/star*(2-a/star))/a


def check(m, rev):
    star, A = optimum(m,rev)
    J, K = (1, 1) if rev else (8*m, 8)
    assert star >= (0.5 if rev else 0.53)-1e-12
    assert (A*m**2 >= .25-1e-12 if rev else A*m**4 >= .15)
    pts = {i/96 for i in range(97)} | {star, nextafter(star, 0), nextafter(star,1)}
    for t in (1., star, 1-star, 1/J**2, K/J**2):
        pts |= {s for i in range(-36, 4) for s in (2.**i*t, 1-2.**i*t,
                star-2.**i*t, star+2.**i*t) if 0 <= s <= 1}
    checks, maximum = 0, 0.
    for a in sorted(pts):
        p = (2*star-a)/star**2 if rev else gate(a, star, J)
        assert p >= -1e-12 and a*p <= 1+1e-12
        if rev:
            assert abs(1-a*p-(1-a/star)**2) < 1e-12
        elif a <= K/J**2:
            assert A*m*m*p >= 1-1e-11
        else:
            assert 2*(1-a*p) <= .9*(a-star)**2+1e-11
        for t in {i/32 for i in range(33)} | {2.**-i for i in range(6,37,3)}:
            b = a*t
            assert -1e-12 <= 1+(b-a)*p <= 1+1e-12
            b = a+(1-a)*t
            loss = b-a if rev else (sqrt(b)-sqrt(a))**2
            x = m*asinh(sqrt((b-a)*p))
            q = exp(-2*x)
            ratio = loss*4*q/((1+q)**2*A)
            assert ratio <= 1+1e-10
            if a == star and t == 1:
                assert abs(ratio-1) < 1e-10
            maximum = max(ratio, maximum)
            checks += 1
    return checks, maximum


print(sys.version)
tests = [weights(n) for n in range(1, 25)]
print('Fourier coefficients, capped moments', *(sum(v) for v in zip(*tests)))
for m in range(1,4):
    for rev in (False, True):
        for r in (2,3,5,8,11,15):
            witness(m, F(r,16), rev)
print('exact count comparisons', 3*2*6*3)
for rev in (False, True):
    results = [check(m,rev) for m in range(1 if rev else 2, 33)]
    print('reflected',rev,'pairs per triangle',sum(n for n,x in results),
          'peak',max(x for n,x in results))
for e in (1,2,3,4,5,10,20,100):
    z, A = optimum(e,False)
    lo,hi = 0,10*e**2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if optimum(mid,True)[1] > A:
            lo = mid
        else:
            hi = mid
    assert optimum(lo,True)[1] > A >= optimum(hi,True)[1]
    print(e, f'{z:.9f}', f'{A:.10g}', hi)
~~~

</details>
