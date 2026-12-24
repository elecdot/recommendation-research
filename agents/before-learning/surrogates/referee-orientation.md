# Independent statistical review of the unequal-budget experiment

25 December 2026 (workspace date). I independently reviewed the four TeX files and the two fixed score tables listed below. All checks were analytic or synthetic. I used no datasets.

## Recommendation

**Retain both monotone rates. Revise the exposition and the comparison to prior work before submission.** I found no counterexample, missing regime or invalid inference in these snapshots. The main contribution I would defend is the joint analysis when both personal channels are unknown. The mixed term has a matching statistical obstruction even if the alternative only counts failures of the unrestricted decoder. Thus allowing an arbitrary sign under the alternative leaves the difficulty intact.

I would give the two-action sign problem a central place in the paper. It exposes why the two budgets enter the same term and why estimating a marginal distribution or fitting each person separately misses the issue. The endpoint argument earns its place because a bounded stochastic decoder imposes a genuine additional restriction. A practical claim for personalized recommendations still needs evidence of a setting where both readings can be independently repeated with stable conditional laws. The existing finite score tables concern the unrestricted policy loss only.

## What is sharp

Write $L_b=\min(b,\log(eN))$. Each entry below is the order of the minimax threshold on the **roster mean square**. For independent draws from an unrestricted population, take the maximum with $1/N$ in each row. The constants depend on the fixed alphabets. The two final rows concern worst cases across values of the revealed channel.

| Null and loss | Allocation | Threshold up to constants |
|---|---|---|
| Unrestricted $D$ or $G$ | All | $1/(tL_t)\vee 1/(sL_s^3)$ |
| Increasing binary decoder | $s\le t$ | $1/(tL_t)\vee 1/(sL_s^3)$ |
| Increasing binary decoder | $s\ge t$ | $1/(tL_t^3)\vee 1/\sqrt{tsL_tL_s}$ |
| Source revealed | Both models | $1/(sL_s^3)$ |
| Target revealed | Unrestricted, increasing respectively | $1/(tL_t)$, $1/(tL_t^3)$ |

Here increasing means weakly increasing. For the monotone null the upper bound transfers to alternatives measured by the unrestricted loss by pointwise domination. Each lower construction violates the smaller loss. In the overlap $t\le s\le C_* t$, $tL_t\le sL_s\le C_*^2tL_t$. The two expressions for the monotone threshold therefore agree up to the stated constants. This also checks the transition at $t=s$.

**When does specifying orientation help?** The monotone crossover for $s\ge t$ is $sL_s\asymp t L_t^5$. It is $s\asymp t^3$ when both caps are below the log scale and $s\asymp t\log^4(eN)$ when both exceed it. For $t\le\log(eN)\le s$ the two terms are $t^{-4}$ and $1/(t\sqrt{s\log(eN)})$. These comparisons affect population risk only above the population floor. If an investigator may freely divide an equal-cost total $T=t+s$, both models have best order $1/(T L_T)$ on a roster. For $s\le t$ the source lower bound forces this order. For $s\ge t$ the mixed lower bound forces it even in the monotone model. Balanced caps attain that order in either model. The orientation advantage is most pertinent when targets are much cheaper or already abundant.

## Checks on the argument

### Sampling, lower bounds and the unrestricted upper bound

* In the symmetric submodel, both signs of the action index must occur. Each component request consumes a fresh slot, including a second component requested conditionally. Conditional independence suffices for this simulation even with cross-person adaptation. In fact, when either paired or separate observations are allowed, the full and separate adaptive experiments have equal minimax thresholds for these marginal losses. Simulate a full policy on the independent-coupling submodel by supplying every requested component on a fresh draw of the same action. This new policy has the same law for every coupling with those marginals. Inclusion of the separate policies gives the reverse inequality. Mandatory pairing uses the distinct constant-fraction argument in `audit.tex`.
* In `audit.tex` lines 357–393 the squared-mean interpolation gives $v^2\asymp a_t^2/d_t^2$ and the one-sided interpolation gives displacement squared $\asymp a_s^2/d_s^4$. The baseline $1/2$ stays in the permitted reference range. Tensorizing the bank laws costs at most $.01$ in total variation. Conditioning the alternative roster costs at most $.02$ more. With population contamination probability $1/(10N)$, all sampled people come from the valid component with probability at least $.9$. One can keep $v=1$ fixed in this example when the target law is revealed, or $u=0$ fixed when the source law is revealed.
* In `audit.tex` lines 405–558 the objectives are uniformly Lipschitz before maximizing. For fixed source the partition is of the **decision variables**. Rank changes need only measurable pieces because convolution is applied to the bounded score. The retained pieces stay above $-2Mw_z$ on the entire target box. The squared Chebyshev factor grows as $\exp(C\sqrt{F/h})$. The kernel tail with exponent $3/4$ dominates this growth since $w_x/h\le D_x$. The integer kernel scale choice works even at the last nontrivial scale by $\lfloor D/2^k\rfloor |v|\ge4\pi-|v|\ge3\pi$. The target-only construction omits this convolution without altering the extrapolation argument.
* For $s\le C_*t$, the transformation $v=u/2-r/4$ keeps $v/u$ between $1/4$ and $3/4$ under validity, even for negative $u$. At zero, $D=r/8$. Using one new source-bank slot for each target request realizes the desired conditional law. This argument depends on $t+s=O(t)$ and does not establish the known-target rate.

### Monotone upper bound

In `orientation.tex` lines 27–99, the sign polynomial is bounded by integrating $\min(k^2,z^{-2})$. Integration through $1/(2k)$ gives a saturated lower constant $1/\pi^2>1/10$. With both intervals crossing, put $a=v$, $b=(v-u)/2$ and denote the increment in the Chebyshev argument by $z$. On a violation $|a|\ge e$ and $|b|\ge e/2$, so

$$
r^2z\gtrsim \min\{rn e^2/(AB),\,r^2e/B\}.
$$

The first entry controls $e^2/h^2$ through the linear term of $(1+r^2z)^2$. The second controls it through the square. The least odd integer at least $n/r$ is at most $3n/r$, hence the target degree is at most $4rk\le12n$ in this score. A fixed sign uses the remaining coordinate alone. Immediate rejection when both signs are fixed and agree is safe on the simultaneous pilot event.

For the determinant step in `orientation.tex` lines 101–136 and `endpoint.tex` lines 12–22, choosing the extreme inputs is essential. If the maximum pair loss $e<F/4$, the policy inequalities give $U\ge3F/4$ and $M_*\ge UF/4$. The stochastic inequalities give the stronger $U\ge3F/2$ and $M_*\ge3UF/4$. Thus $U=0$ never requires division. With $H\le3\max(U,B)$ the determinant score dominates $F^2/h^2$ when $F\ge h$, and is bounded by a constant times $r^8$ throughout the normalized pilot box. Freezing the pilot decoder gives the required residual bound off the simplex.

For `endpoint.tex` lines 24–64 the attainable half-difference interval has Hausdorff speed at most one in its fitted center because $|u|\le\min(p,1-p)$. The row sup norm becomes the sum of absolute errors in center and half-difference. This justifies retaining the true center. When $p=0$ or $1$, $u=0$ and the interval is constant. Complementation preserves increasing decoders. Both branch products must be nonpositive at a valid point, including on the diagonal $p=q$. On the active branch $p\ge R/2$. If $R_0\ge 8B$, direct expansion gives $|Q-Q_0|\le2BR_0+2AB$ and $R\ge3R_0/4$, proving the scale used there.

The small-center argument in `endpoint.tex` lines 66–137 withstands the following checks.

1. The last dyadic $\chi$ lies in $[r^{-2},2r^{-2})$, including $r=1$. At $R=0$ all windows vanish on feasible probabilities. Below half the last scale, $f\le R\le10h$. This case can be included by enlarging the additive constant in the lower certificate.
2. For $z\le\chi$, $l>1$ gives $l\arcsin\sqrt z\le\pi/4$. The sinc bound gives $L_l\ge8/\pi^2$ and the binomial tail is at least half. For all feasible $z$, its upper bound follows by summing at most $2^{16d}$ in binomial coefficients and taking out $L_l^{8d}$.
3. For the valid tail $v>256$, the product in the proof is at most $v(2^{20}/v^4)^d\le2^{20}v^{-3}$. Its dyadic sum is below one. The other windows contribute at most $512$. The factor $v$ prevents a logarithmic loss as $R$ tends to zero.
4. On the selected window $P_j/2\le R\le P_j$, $|Q|\ge Rf/2$, $|X|\ge f$ and $d\ge r\sqrt{\chi}/2$. The increment $d^2\psi Q/(256P_j)^2$ is at least a constant times $(r^2 f/B)\min(kf/A,1)$ when $f>0$. This reproduces the two cases of the sign score. Other windows are nonnegative at feasible inputs.
5. On the **full** normalized pilot box, $W_j$ is a polynomial of degree at most $1+16d(l-1)=O(r)$. Its bound on $[0,1]$ is at most $64$, so the shifted Chebyshev expansion bounds it by $\exp(Cr)$ on $[-1/5,1]$. The remaining factor has log supremum $O(d(1+\log(1/\chi)))=O(r)$, since $\sqrt\chi(1+\log(1/\chi))$ stays bounded. The number of windows and conversion to monomials preserve the exponential coefficient bound. Positivity outside the feasible set is unnecessary.

### Mixed lower bound and finite-sample validity

For the first term, lines 143–148 of `orientation.tex` fix the target and use one-sided endpoint interpolation. For the mixed term, $AB/(rn)$ has the required order. Skipping the construction for $B>A rn$ is safe because $B n/(A r^3)>n^2/r^2\ge1$. Otherwise $g_-\le10^{-4}$, $g_+\le .002/\sqrt{40}$ and $g^2-\mu^2=2\cdot10^{-7}/(rnk)$. The weak sign at the left endpoint allows slope zero. The two split weights are nonnegative since $|\mu|\le g$ and their nodes stay in the valid intervals. For a second way to see interpolation, let $m_j(z)$ be the split average of $\theta^j$. Then

$$
m_0=1,\quad m_1=0,\quad
m_j=2\mu m_{j-1}+(z-\mu^2)m_{j-2}.
$$

It has degree at most $\lfloor j/2\rfloor$ and $m_j(\mu^2)=0$ for $j>0$. Interpolation through $4n$ therefore covers $8n+1$ powers, exceeding $r(2k-1)+n\le7n$. The signed evaluation weights normalize as in the one-interval lemma. The nonempty Fourier tails start at $L+1$ even if only the target degree clips. Each other factor is at most $\exp(c_0^2 L)$. If neither degree clips the bank laws coincide exactly.

The validation proof in `audit.tex` lines 560–646 remains uniform. With validation size $n_b$ for each coordinate, $n_b w_b^2\gtrsim L_b$ and every required degree is at most $C(1+\gamma L_b)$. Choose the minimum budgets large enough and $\gamma$ small enough that all subset products exist. The overlap factorial moments bound the second moment of each power by $\exp(Cj)$ with a constant independent of small $\gamma$. Only after this bound should one shrink $\gamma$ to absorb $\exp(C(r+n))$ into $C'N^{1/2}$. On the simultaneous pilot event, conditional on all parameters and pilots, the validation mean has variance at most $C'N^{-1/2}$. Bounded smaller caps allow a constant upper bound under the stated empty-alternative convention. The population transfer uses $\operatorname{Var}(F^2)\le\mathbb E F^2$. For the unsquared mean it uses $\operatorname{Var}(F)\le\mathbb EF$ and Jensen on the roster. Taking a square root of the population floor would give a weaker result.

## Identification and its relation to detection

In `finite.tex` lines 26–118, symmetry removes all odd powers in the lower witnesses. The remaining moments have rectangular degrees $(\lfloor t/2\rfloor,1)$ in $(u^2,v^2)$, including $s=3$. The signed polynomial dual follows from closedness of the hypograph in moment coordinates, since its zeroth coordinate bounds the free measure's mass along convergent sequences. The proposed degree-five majorant has value one at zero. For $z\le1/3$ the right side of its majorization check equals $1-8z/(1+2\sqrt z)^2\ge1/(1+8z)$, and the other interval follows from $(1-z)(3z-1)\le1/3$. The six-node contrast is strictly positive above $1/16$. The ten-source threshold therefore holds in the stated experiment.

**Suggested bridge.** At fixed $t,s$, let $c(u,v)$ be the two-stream count probability vector and $g=G^2$. The null hull $\operatorname{conv}\{c:g=0\}$ and the projection onto counts of $\operatorname{conv}\{(c,g)\}\cap\{R\ge\rho\}$ are compact and convex. Above the largest hidden value they are disjoint by the symmetric sign reduction. Strict separation gives a bounded count score with a fixed gap. Hoeffding gives uniform consistency on both populations and independent heterogeneous rosters. Below the hidden value, sample the two exact matching priors independently across people. Conditioning the alternative on its empirical risk exceeding $\rho$ changes total variation by $o(1)$. Thus for $s=2,3$, both thresholds converge to $M_d$ as $N\to\infty$ at fixed caps. This argument makes no boundary claim at equality for a fixed roster and provides no uniform convergence speed when the caps grow.

**Independent check with the target revealed.** For two actions reflect both signs so $v\ge0$. When $0<v<1$, monotone validity means $u\in[v,1]$ and the loss for $u<v$ is $\min(v,v-u)$. With $a=(v-u)/(1-v)$, the polynomial $q(u)=(1+T_t(1+2a))/2$ is in $[0,1]$ on the valid interval and at least one outside it on the parameter domain. Matched moments imply $\mathbb E q\le1$. The maximum of the squared loss divided by $q$ over violations is attained as a hidden risk by the one-point extrapolation construction. At fixed $a>0$ the numerator is maximized by $u=0,v=a/(1+a)$. The resulting worst hidden mean square equals

$$
\sup_{0<v<1}v^2\,\operatorname{sech}^2(t\,\operatorname{arctanh}\sqrt v).
$$

This also holds for the monotone null with unrestricted $G$ in the alternative since the maximizing atom has $u=0$. For the unrestricted null apply the argument to $u^2,v^2$ at degree $d=\lfloor t/2\rfloor$ with fair independent source orientation, using $(v-|u|)^2\le(v^2-u^2)/(1-u^2)$ on violations. The result is $\sup_{0<v<1}v^2\operatorname{sech}^2(d\,\operatorname{arctanh}v)$. For $v=0$ the risk is zero. For $v=1$ validity forces the source to the corresponding endpoint or endpoints, determined by the first moment for the increasing case and second for the unrestricted case. When $d=0$ the latter supremum is one. If target values vary, the moment bounds apply conditional on the revealed target. Rescaling the hyperbolic arguments gives orders $t^{-4}$ and $t^{-2}$ respectively, consistent with the large-population limits. These are referee calculations for the sign experiment, with no corresponding exact claim for the stochastic loss at arbitrary baselines.

## Prior art and significance

I searched for channel comparison, latent support restrictions, moments of unequal binomial counts, Gaussian cones, paired sign restrictions and capped repeat sampling. The closest objections to novelty are concrete.

* The availability of rectangular mixed moments and linear programming for functionals of a bivariate mixing law are established. Kline and Walters use exactly this observation family after $(p,q)=((1+u)/2,(1+v)/2)$ and discuss directional support mass. Their constraints use a given count law. The worst hidden value also optimizes over the valid reference law. I would cite them next to the finite theorem. [Kline and Walters, Lemma 1, Eq. (5) and discussion, pp. 771–773](https://eml.berkeley.edu/~pkline/papers/Kline%20Walters%20RD%20EMA21%20plus%20supp.pdf#page=8).
* The Gaussian predecessor goes further than the one-sided quota. Its squared filling distance contains the minimum of two positive energies per component. For singleton sides, use means $v,v-u$ and a second copy with both signs reversed. The two squared minima sum to the exact two-action $G_\uparrow^2$. Their general sufficient threshold in §S2.7 uses $\log(ed)\sum_j m_j/\log^4(em_j)$, of order $N\log(eN)$ with $2N$ singleton blocks in one sign direction. Their sharp four-layer example uses growing block sizes. This geometric overlap deserves an explicit comparison. The singleton bound does not give the unequal-cap mixed term. [Zhang, Yau and Wu, p. 14](https://arxiv.org/pdf/2612.36010v1#page=14), [Theorem S2.3](https://arxiv.org/pdf/2612.36010v1#page=54), [§S2.7](https://arxiv.org/pdf/2612.36010v1#page=65).
* The original one-interval interpolation obstruction, including the matching atom mass, is explicit in [Juditsky and Nemirovski, Eqs. (41)–(43)](https://www2.isye.gatech.edu/~nemirovs/AnnStat_Posit_2002.pdf#page=18). The pairwise sign hypothesis also has an exact precedent in [Kim, Eq. (1.1) and §9](https://arxiv.org/pdf/2608.10294#page=2), which studies a fixed finite vector. Here each person may occupy a different sign region and the separation concerns their aggregate violation.
* Joint $W_1$ estimation already gives the equal-budget unsquared policy bound in the stated sparse regimes. The stopped-bank reduction, population versus fixed-bank distinction and $bL_b$ scale also have close precedents in single-rate binomial extrapolation. [Korlakai Vinayak, Kong and Kakade, Proposition 2.1](https://arxiv.org/pdf/1911.12568#page=7), [J. Zhang, Wen and Chen, Theorem 4](https://arxiv.org/pdf/2612.08876v1#page=3).
* Binary-target simulability is classical zonotope membership. Projecting away the constant vector yields the free-offset policy condition. The finite-dimensional geometry alone is a weak novelty claim. [Bertschinger and Rauh, Proposition 9 and Lemma 10](https://arxiv.org/pdf/1401.3146#page=6).

An additional way to see why equal caps alone are a modest contribution is to smooth $F^2/h^2$ in **all** coordinates at width $w$ and degree $D$ for $h=w/D$. Lipschitz continuity, positive smoothing and the second displacement moment immediately give the two certificate inequalities at that resolution. The stronger directional precision requires a different argument. I did not locate a theorem yielding the joint unrestricted and monotone rates or the exact saturation at ten source readings. This is a bounded search and cannot certify priority.

## Independent checks and snapshots

The three-action check eliminated two endpoint variables by exact Fourier–Motzkin elimination, with both anchored and free intercepts. It checked 28,812 cases on the grid of sixths with sorted source probabilities. All inequalities held. Pairwise validity coexisted with a positive three-action loss in 1,054 cases for $G_\uparrow$ and 428 for $D_\uparrow$. The dyadic check used de Moivre's identity and exact binomial sums at 4,938 positions and scales through $r=129$, including zero. The largest sampled upper envelope of the valid window sum was below $27.44$.

Nine lower-bound allocations covered unclipped counts, only one clipped degree and both clipped degrees. To avoid rounded Chebyshev nodes, the replay sums powers of $2\cos(j\pi/(4n))$ over each parity by the roots-of-unity filter. The recurrence for $m_j$ removes the apparent square roots. The factor $z-\mu^2$ cancels the denominator in the Lagrange weights for every power above one. Cancellation held through $8n+1$ and failed at $8n+2$ in all nine checks. The smallest computed atom exceeded $.999987$. The exact joint Fourier tail sums satisfied the bound.

For the scores, direct binomial evaluation on a tensor grid followed by exact interpolation in homogeneous coordinates recovered the Bernstein coefficients. This uses neither the manuscript's flag decomposition nor its power expansion. The cases below use $N=10{,}000$, integer weight scale $10^8$, degree elevation by 32, and the same upward padding as `finite.tex`. The final column rounds the sufficient separation upward.

| $(t,s)$ | Null coefficient maximum | Global lower bound on expected score minus $G^2$ | Rejection cutoff | Sufficient risk |
|---|---|---|---|---|
| $(8,2)$ | $41722659401723/441750400000000$ | $0$ | $.12929860$ | $.16414871$ |
| $(18,4)$ | $263550609294223796118743/7089625215074304000000000$ | $-340941/169500800000000$ | $.05885952$ | $.08054492$ |

The reverse allocations' examples have equal moments through the available source orders and yield hidden population risks $1/4$ and $9/100$. These comparisons prove a strict allocation difference for the chosen designs. The checks establish no optimality of either score. Finite checks supplement the analytic arguments.

The packet was outside the index when the review began at `a82f5e0db544704a1a2b866cd55f6b51b509a3ac`. I verified that commit `4a31c5c6a7d5f765a534981d12e61f905176a405` preserves the reviewed text and tables. Adding one trailing newline to each of the three included TeX files reproduces their initial digests. These SHA-256 values identify the **committed** packet and the independent replay.

~~~text
e51497a8fd8cad6d39ffa26c8dbc85ac0217158c8ee016a704e39aceb296ff1c  audit.tex
2ba234ba8397d5c23ffe7b5ee3dddb75495f7a52a1053f453b23ee84d659a9da  orientation.tex
e98d6c892a9a90d20c5db275570e74bdcdafe7411050c59ef6c08c51fa523d9e  endpoint.tex
251cb7404d887f36f3070488d0a2fddb48081cd95fef577e81044b02f01b4759  finite.tex
9153a74f630f799fa647fcaed6300fd5bebd379ca4988f8eff5448ea510b12fd  weights8.txt
b66bf79058bb32e4c82762375868a26dee86f43736eee9bfa64316707a975156  weights18.txt
fbc425c3b20878cf3a87415e85d8bb7f6d1706337cb3c98e0dfe5e79531dab9f  uv.lock
c596fa3dc7db32842035466b14248aa8a37f072daab507ad25ee60f5c77e24d3  embedded Python replay
~~~

<details>
<summary>Independent check code and command</summary>

Run from the repository root. I used CPython 3.12.16 under the root uv project with no training, data split or stochastic simulation. Only the two integer score tables enter as files. Logarithms select the integer caps, and the assertions for the resulting algebraic checks use integers or rational numbers.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
report=agents/before-learning/surrogates/referee-orientation.md
awk '/^~~~python$/ {emit=1; next} /^~~~$/ {emit=0} emit' "$report" |
  taskset -c 0,1 uv run --locked --offline python -W error -
~~~

~~~python
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, factorial, isqrt, lcm, log, prod
from pathlib import Path
import sys


def optimum(x, y, m, anchored):
    # Grid units for x and y are sixths. For tolerance h (units of integer grid), unknown endpoint probabilities
    # a,b must satisfy 0<=a<=b<=1 and y_i-h <= (m-x_i)a+x_i b <= y_i+h.
    # Alternatively free intercept with 0<=b-a<=1. Eliminate a,b by
    # Fourier-Motzkin, no sign cases or decoder formulas.
    ineq = []
    if anchored:
        ineq = [(-1, 0, 0, 0), (0, 1, 0, 1), (1, -1, 0, 0)]
    else:
        ineq = [(1, -1, 0, 0), (-1, 1, 0, 1)]
    for u, v in zip(x, y):
        ineq += [(m - u, u, -1, v), (u - m, -u, -1, -v)]
    for _ in range(2):
        pos = [row for row in ineq if row[0] > 0]
        neg = [row for row in ineq if row[0] < 0]
        nxt = set(row[1:] for row in ineq if not row[0])
        for a, b in product(pos, neg):
            nxt.add(tuple(a[0] * bi - b[0] * ai for ai, bi in zip(a[1:], b[1:])))
        ineq = nxt
    lo = Q(0)
    for c, d in ineq:
        assert c <= 0 and (c < 0 or d >= 0)
        if c < 0 and d < 0 and lo * (-c) < -d:
            lo = Q(d, c)
    return lo


def pair(x, y, i, j, m):
    p, q = x[i] + x[j], y[i] + y[j]
    u, X = x[i] - x[j], y[i] - y[j]
    G = max(0, min(X, X - u), min(-X, u - X))
    if p < q:
        p, q, u, X = 2 * m - p, 2 * m - q, -u, -X
    det = p * X - q * u
    D = Q(0)
    if X * det > 0:
        D = min(Q(abs(X), 2), Q(abs(det), 2 * p))
    if D == 0:
        assert X * (p * X - q * u) <= 0
        assert -X * (-(2 * m - p) * X + (2 * m - q) * u) <= 0
    return G, D


def check_triples(m):
    rng = range(m + 1)
    checks = missingG = missingD = flatg = flatd = 0
    for x in combinations_with_replacement(rng, 3):
        U = x[-1] - x[0]
        for y in product(rng, repeat=3):
            checks += 1
            G = 2 * optimum(x, y, m, False)
            D = optimum(x, y, m, True)
            ee = [pair(x, y, i, j, m) for i, j in combinations(range(3), 2)]
            eG, eD = map(max, zip(*ee))
            det = abs((x[0] - x[1]) * (y[2] - y[1]) - (x[2] - x[1]) * (y[0] - y[1]))
            z = Q(det, U) if U else Q(0)
            assert G == max(eG, z)
            assert D == max(eD, z / 2)
            assert G <= U + eG and D <= Q(U, 2) + eD
            if U:
                assert G <= 2 * eG + 2 * z and D <= eD + z
            missingG += int(eG < G)
            missingD += int(eD < D)
            flatg += int(eG == 0 and G > 0)
            flatd += int(eD == 0 and D > 0)
    print(
        "triples",
        checks,
        "pair maxima too small",
        missingG,
        missingD,
        "pair null but triple violates",
        flatg,
        flatd,
        flush=True,
    )


def cheb(n, x):
    a, b = Q(1), x
    for _ in range(n):
        a, b = b, 2 * x * b - a
    return a


def window(r, j, z):
    scale = 1 << j
    d = isqrt(r * r // scale)
    ell = max(1, isqrt(scale) // 2)
    v = z * scale
    # De Moivre instead of dividing a near-cancellation of Chebyshev polynomials.
    v0 = (ell - 1) // 2
    poly = (
        sum((-1) ** i * comb(ell, 2 * i + 1) * z**i * (1 - z) ** (v0 - i) for i in range(v0 + 1))
        / ell
    )
    L = poly**2 * ((1 - z) if not ell % 2 else 1)
    assert L == (1 - cheb(ell, 1 - 2 * z)) / (2 * ell**2 * z) if z else L == 1
    if v:
        assert 0 <= L <= min(1, 16 / v)
    if v <= 1:
        assert L >= Q(81, 100)
    a, b = L.as_integer_ratio()
    tail = Q(
        sum(comb(16 * d, i) * a**i * (b - a) ** (16 * d - i) for i in range(8 * d, 16 * d + 1)),
        b ** (16 * d),
    )
    W = v * tail
    if v:
        assert 0 <= W <= v * min(1, (64 / v) ** (8 * d))
    if Q(1, 2) <= v <= 1:
        assert W >= Q(1, 4)
    worst = W if v <= 256 else W * max(1, cheb(d, 1 - (v / 256) ** 2) ** 2)
    if v > 256:
        assert worst <= 2**20 / v**3
    return worst


def check_windows():
    checks = 0
    peak = Q(0)
    for r in (1, 2, 3, 7, 8, 15, 16, 17, 32, 47, 64, 65, 129):
        nj = (r * r).bit_length()
        for z in {Q(0)} | {Q(q, 2**i) for i in range(nj + 4) for q in (Q(1), Q(3, 4), Q(7, 8))}:
            val = sum(window(r, j, z) for j in range(nj))
            assert val < 513
            peak = max(peak, val)
            checks += nj
    print("dyadic scale checks", checks, "peak null envelope", float(peak), flush=True)


def exact_sqrt(q):
    a = Q(isqrt(q.numerator), isqrt(q.denominator))
    assert a * a == q
    return a


def highmomints(D, j, odd):
    # mean of [2*cos(k*pi/D)]^j over k=0..D with a given parity
    # (half weight on endpoints). Pair exponentials at opposite frequencies.
    return sum(
        ((-1) ** (abs(j - 2 * a) // D) if odd else 1) * comb(j, a)
        for a in range(j + 1)
        if (j - 2 * a) % D == 0
    )


def check_prior(N, t, s):
    L = ceil(4 * (1 + log(N)))
    r, n = min(t, L), min(s, L)
    H = 40 * exact_sqrt(Q(r * s, n * t))
    assert t <= s and H <= r * n
    k = (n + r - 1) // r
    if k % 2 == 0:
        k += 1
    assert n <= r * k <= 3 * n
    left = exact_sqrt(H / (r * n)) / 10000
    right = 20 * left / (H * k)
    g, mu = (right + left) / 2, (right - left) / 2
    D = 4 * n
    eta = D**2 * (g * g - mu * mu) / (Q(1, 4) - g * g)
    mass = 2 / (1 + cheb(D, 1 + 2 * eta / D**2))
    assert mass >= Q(999987, 1000000)
    assert r * (2 * k - 1) + n <= 2 * D + 1
    # w = z-mu^2 = a+b*x, x=2 cos(j*pi/D).
    a = (Q(1, 4) + g * g) / 2 - mu * mu
    b = (g * g - Q(1, 4)) / 4
    den = lcm(mu.denominator, a.denominator, b.denominator)
    a = int(a * den**2)
    b = int(b * den**2)
    m = int(2 * mu * den)
    eo = [[highmomints(D, j, o) for j in range(D + 1)] for o in (False, True)]
    # R_p = E[(theta*den)^p | z] / (w*den^2), p>=2.
    # R_2=1 and R_1=0. The signed Lagrange weights contribute
    # (-1)^j times the endpoint factor divided by w, up to a common multiplier.
    old, cur = [], [1]
    for p in range(2, 2 * D + 3):
        quad = [sum(c * x for c, x in zip(cur, h)) for h in eo]
        assert (quad[0] == quad[1]) == (p <= 2 * D + 1)
        assert len(cur) <= p // 2
        nxt = [m * c for c in cur] + [0]
        for i, c in enumerate(old):
            nxt[i] += a * c
            nxt[i + 1] += b * c
        while not nxt[-1]:
            nxt.pop()
        old, cur = cur, nxt
    B2 = Q(r, 1024 * t)
    A2 = Q(n, 1024 * s)
    tail = (1 + B2) ** t * (1 + A2) ** s - sum(comb(t, i) * B2**i for i in range(r + 1)) * sum(
        comb(s, i) * A2**i for i in range(n + 1)
    )
    assert 0 <= tail <= Q(1, (100 * N) ** 2)
    print(
        N,
        t,
        s,
        "r,n,k,H",
        r,
        n,
        k,
        H,
        "matches through",
        2 * D + 1,
        "atom",
        float(mass),
        "ratio to TV² cap",
        float(tail * (100 * N) ** 2),
    )


def interpolate_homogeneous(n):
    inv = [[0] * (n + 1) for _ in range(n + 1)]
    for j in range(n + 1):
        column = [(-1) ** (n - j) * comb(n, j)]
        for r in range(n + 1):
            if r == j:
                continue
            column = [-r * a + (n - r) * b for a, b in zip(column + [0], [0] + column)]
        for row, val in zip(inv, column):
            row[j] = val
    assert all(sum(row) == factorial(n) * comb(n, i) for i, row in enumerate(inv))
    return inv


def compose(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def score_bounds(d, r, W, alt):
    n, m = d + r + 32, r + 32
    ia, ib = interpolate_homogeneous(n), interpolate_homogeneous(m)
    vals = []
    den = (2 * n) ** d * (2 * n * m) ** r * 10**8
    for h in range(n + 1):
        v = [
            sum(W[i][j] * comb(d, i) * (n + h) ** i * (n - h) ** (d - i) for i in range(d + 1))
            for j in range(r + 1)
        ]
        row = []
        for k in range(m + 1):
            q = sum(
                v[j] * comb(r, j) * (n * m + h * k) ** j * (n * m - h * k) ** (r - j)
                for j in range(r + 1)
            )
            if alt:
                q -= den // ((n * m) ** 2) * (h * (m - k)) ** 2
            row.append(q)
        vals.append(row)
    coeffs = compose(compose(ia, vals), list(zip(*ib)))
    denom = factorial(n) * factorial(m) * den
    coeffs = [
        (Q(z, denom * comb(n, i) * comb(m, j)), i, j)
        for i, row in enumerate(coeffs)
        for j, z in enumerate(row)
    ]
    return min(coeffs), max(coeffs)


print(sys.version)
check_triples(6)
check_windows()
for cfg in [
    (10000, 5, 8),
    (10000, 4, 10),
    (10000, 1, 40),
    (10000, 10, 16),
    (10000, 20, 32),
    (50, 8, 320),
    (1000, 5, 512),
    (18, 64, 400),
    (1000, 128, 800),
]:
    check_prior(*cfg)
for t, s, cut, sep in [(8, 2, ".12929860", ".165"), (18, 4, ".05885952", ".081")]:
    path = Path(f"agents/before-learning/surrogates/weights{t}.txt")
    weights = [list(map(int, row.split())) for row in path.read_text().splitlines()]
    full = [[weights[min(i, t - i)][min(j, s - j)] for j in range(s + 1)] for i in range(t + 1)]
    null = score_bounds(t, s, full, False)
    alt = score_bounds(s, t, list(zip(*full)), True)
    span = Q(max(max(w) for w in weights) - min(min(w) for w in weights), 10**8)
    lo, hi = min(null[0], alt[0])[0], null[1][0]
    precision = 10**12
    pad = span * Q(1 + isqrt((3 * precision**2) // 20000), precision)
    assert 20000 * pad**2 >= 3 * span**2
    assert Q(cut) == Q(ceil((hi + pad) * 10**8), 10**8)
    assert Q(sep) >= Q(cut) + pad - lo
    print(
        (t, s),
        "cap",
        hi,
        "slack",
        lo,
        "span",
        span,
        "threshold",
        cut,
        "enough",
        float(Q(cut) + pad - lo),
    )

# The six-node witness for d=4. Solve for the alternating coefficients
# using derivatives of the nodal polynomial.
roots = [Q(j, 10) for j in [0, 4, 5, 7, 9, 10]]
zs = [a**2 for a in roots]
weights = [1 / prod(a - b for b in zs if a != b) for a in zs]
normalizer = sum(w / z for w, z in zip(weights[1::2], zs[1::2]))
assert all(sum(w * z**j for w, z in zip(weights, zs)) == 0 for j in range(5))
risk = -sum(w * (1 - a) ** 2 for w, a in zip(weights[::2], roots[::2])) / normalizer
assert risk == Q(534247, 8446684) > Q(1, 16)
print("hidden risk", risk)
~~~

</details>
