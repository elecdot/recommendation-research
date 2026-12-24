# Referee report on Testing personalized comparisons of experiments with unequal replication budgets

25 December 2026 · First mathematical review

**Recommendation.** Major revision of the original draft. I find the two rates in its Theorem 1 supported under the stated experiment. The strongest argument for a theory journal is how the test handles a feasible set moving with a second noisy channel. The first draft understated the overlap with recent orthant testing and overstated what the raw moments tell us. The revision addresses those objections and adds a sharp identification example. I would advance this work to a further independent review.

I read the initial [manuscript](audit.tex) before the author revised it. Its SHA-256 was `93bded2818dc897a2864ef8c0e51c9f2b0527c92c00c66ea157ae7195f75a7c7`. All line references in the first two sections below refer to that file. I later checked the following revision and its includes. I contributed arguments for the new monotone decoder results during review, including the curved prior and endpoint windows. My evaluation of those additions is a technical check by a contributor. Independent assessment of those arguments must come from another reader. My assessment of the original theorem and the finite comparisons is independent.

| Revision examined | SHA-256 |
| --- | --- |
| [audit.tex](audit.tex) | `e51497a8fd8cad6d39ffa26c8dbc85ac0217158c8ee016a704e39aceb296ff1c` |
| [orientation.tex](orientation.tex) | `ac06eee5e5254632baad3d3e3dae4acba77f89acbed3be9cbac973e4727c0926` |
| [endpoint.tex](endpoint.tex) | `9a3f8f608e30b70f76388bebbe32999a68e352fcb7952e5508f213bf8eda31ba` |
| [finite.tex](finite.tex) | `76ca20854d0e907336cc888276decbb8c88d33592cdf143d2dfa55ed9dddf2b7` |

## Corrections and qualifications

| Original passage | Finding | Status in the revision |
| --- | --- | --- |
| Abstract, lines 46–47 | The same rate applies to the **mean square** of the personal policy excess. For $\mathbb E G$ the replication rate is $\sqrt{r_{t,s,N}}$. The population term remains $1/N$ because $\operatorname{Var}(G)\le\mathbb E G$. | Corrected and proved separately. |
| Lines 189–191, 316–322 | Exact equality at fixed budgets holds for population observation laws. The finite roster argument conditions the alternative prior and only needs small total variation. Distinct fixed rosters need not have equal observation laws. | The proof distinguishes them. Make “population” explicit in the early summary too. |
| Lines 199–201 | A logarithmic transition in “recoverable moments” is misleading. For $X\sim\mathrm{Bin}(t,p)$, the falling-factorial ratio $(X)_j/(t)_j$ is bounded by one and unbiased for every $j\le t$. Hoeffding gives simultaneous absolute error $O_p(\sqrt{\log(2t)/N})$ for their averages. | Corrected to Wasserstein-1 accuracy. |
| Lemma 2, lines 220–226 | The interval must be closed for the exact formula. At $d=1$, $I=(0,1)$ and $x_*=1+\eta$, the claimed atom has mass $1/(1+\eta)$. The rest of its law puts positive mass above zero, forcing a mean above one. | Closed interval and integer degree now specified. Both applications already used closed intervals. |
| Lemma 6, lines 426–434 | The slopes of the affine pieces must be bounded in the dual of the maximum norm. | Corrected with explicit $\ell_1$ bounds and a joint Lipschitz constant. |
| Lines 495–496, 528–553 | Validation bounds require a pilot **in** $\mathcal E$ that did not reject. Consider all-zero pilot coordinates, Bernoulli means $1/2$, $N=1$, and large $b$. This event has positive probability and passes the pilot. Yet $\mathbb E U_1^2\ge b/(4B^2)$ and the claimed upper bound $1+1/(nw_b^2)$ stays bounded. | Conditioning now explicit. The probability of $\mathcal E^c$ is separately charged. |
| Lines 569–576 | Revealing a channel still leaves a worst case over the revealed values. An identity source simulates every target. An action-independent target is always simulable. | Quantifier and examples added. |
| Lines 592–595 | Fixing the sign of the decoder removes one construction. The original source cost persists for $s=O(t)$ when the two channels vary jointly. | Addressed by a new proposition and the unequal-budget extension. |

## Reconstruction of Theorem 1

**Definitions and scope, lines 75–176.** The row-stochastic comparison has the right direction and normalization under [Raginsky, Eqs. (1) and (3)](https://maxim.ece.illinois.edu/pubs/raginsky_ISIT11.pdf). The differences of lotteries are precisely the zero-sum vectors with $\ell_1$ norm at most two. Split into positive and negative parts and add equal missing mass to each. Interchanging two compact convex choices then gives the oscillation formula for $G$. For binary scores $G\le 2D$. The example $(.8,.9)$ versus $(.05,.15)$ has $G=0$ and $D=3/68$. In the new cost example, integration over the interval between thresholds gives squared threshold error divided by four for a uniform cost on $[-1,1]$, and divided by two on $[0,1]$. The interpretation requires the specified linear score, one fixed decoder per person, and the stated cost law.

The model needs fresh draws conditional on each history and the next requested action. Conditioning retrospectively on a whole adaptive action sequence would generally break independence. The lower bound uses independent components as an allowed submodel. The upper bound uses disjoint draws. Thus arbitrary coupling within a draw causes no gap. Splitting compulsory pairs loses only constants except at bounded caps, where the definition allowing an empty alternative matters.

**Lower bounds, lines 217–326.** At the Chebyshev extrema the signed interpolation weights have sum one and total variation norm $T_d(z_*)$. The positive part therefore has mass $(1+T_d(z_*))/2$. The normalization and the factor two in the atom are correct. Products of standardized centered signs are orthonormal under the common reference. The two in the coefficient bound cancels the half in total variation. With $q=4e/(3\cdot32^2)$ the nonzero remainder is bounded by $\sqrt{q^{d_b+1}/(1-q)}<1/(100N)$.

The action flips use one unused sign per revealed component. Even a design that stops early, switches people, or chooses whether to see the second component is a randomized function of these banks in the submodel. The reduction does not cover informative observed covariates or a pooled budget. Contraction across opposite rows and a symmetric decoder give $G=(|v|-|u|)_+$ and $D=G/2$, including $u=0$.

For the source, $v^2/(a^2-v^2)=\eta/d^2$. Symmetrizing square roots matches moments through $2d+1$ and gives squared loss of order $a^2/d^2\asymp1/(tL_t)$. The target point lies $\eta a/d^2$ outside a one-sided interval, giving order $a^2/d^4\asymp1/(sL_s^3)$. Tensorization costs at most $.01$, then conditioning the alternative roster costs at most $.02$. Prior total error at least $.97$ excludes worst-case errors both at most $.25$. The additional contamination of mass $1/(10N)$ gives risk $1/(40N)$ for $D$, and leaves all observations unchanged with probability at least $.9$ in a coupling. This argument uses sampling of people.

**Upper bounds, lines 330–565.** The support function in Lemma 4 equals $\max_a\|R_a\|_1/2$ by concentrating the weight on a maximizing row. For fixed source, resolving the maximizing output column for each decoder row, or the sign of each coordinate for $G$, produces finitely many polyhedra. Full-rank active systems suffice even when a cell has lower dimension. The finite enumeration gives Borel pieces. Only their maximum needs to be Lipschitz in the source.

I checked three potential failure points in the certificate.

1. At the scale chosen in Lemma 5, $n_k|v|\ge4\pi-|v|\ge3\pi$. The tail bound survives rounding. On $|v|\le1/D$ the unnormalized product is uniformly positive, so normalization costs $O(D)$. The null integral reduces to a constant times $\int_0^\infty\exp(C\sqrt u-cu^{3/4})\,du$, finite for every fixed $C$.
2. Truncating at $-Mw_z$ retains every piece that could be nonnegative in the target box. All retained negative arguments map into the Chebyshev interval. The active piece yields $S_0\gtrsim F^2/h^2$. Positive convolution preserves this bound up to a constant subtraction because the mean squared source displacement is $O(w_x^2/D_x^2)$. Separate evenness removes sine terms. Tensor cosine orthogonality and the recurrence bound $\|T_j\|_{\rm coeff,1}\le3^j$ control monomial growth uniformly in pilot locations.
3. For two independent $j$-subsets with overlap $J$, the exact second moment before bounding is $\mathbb E[v^{2(j-J)}(\mathbb E Z_i^2)^J]$. Using $(j)_k/(n)_k\le(j/n)^k$ yields the displayed bound. With fixed alphabet sizes one can choose the degree multiplier after fixing the exponential coefficient bound. Indeed $D_t+D_s\le 2+2\gamma\log(eN)$. Taking $2C\gamma\le1/2$ plus the per-coordinate degree constraint suffices. The conditional variance of the mean is $O(N^{-1/2})$. Chebyshev and the pilot union bound cost $.02$ together. For the population $\Pr(\overline{F^2}<R/2)\le4/(NR)$ fits the remaining allowance when $NR\ge20$.

The proof gives existence, with potentially very large constants. Bounded budgets can fall in a region where the upper bound has no nonempty alternative. The separate finite analysis is therefore valuable.

## Relation to prior work

The one-sided interpolation obstruction is explicit in [Juditsky and Nemirovski, pp. 515–516, Eqs. (41)–(43)](https://www2.isye.gatech.edu/~nemirovs/AnnStat_Posit_2002.pdf) and used for the [Gaussian orthant by Blanchard, Carpentier and Gutzeit, Theorem 3.6](https://arxiv.org/pdf/1702.03760). More importantly, [Zhang, Yau and Wu, Supplement Theorem S2.3, Eqs. (S2.5), (S2.8)–(S2.9) and §S2.6](https://arxiv.org/pdf/2612.36010v1) already treat the sharp Gaussian rate. Set their quota to zero and divide squared distance by dimension. This gives the cubic logarithm, with a squared Chebyshev test and matching interpolation construction. The original discussion missed this comparison. The revision now credits it.

The trigonometric localization itself follows from the stronger bound in [Ivanov, Petrushev and Xu, Theorem 2.2](https://arxiv.org/pdf/0809.3421). Squaring the modulus and normalizing gives a positive kernel by Parseval. The manuscript's elementary product argument is useful for seeing why exponent $3/4$ works. For two binomial streams, [Korlakai Vinayak, Kong and Kakade, Proposition 2.1](https://arxiv.org/pdf/1911.12568) already give a joint distribution bound implying the unsquared population $G$ upper rate with equal sparse budgets. The sign counts there suffice for this reduction only in the binary two-action problem. [Kania, Wasserman and Balakrishnan, §§3–5](https://arxiv.org/pdf/2504.13977) test reference mixing laws and homogeneity. [Kim, Eq. (1.1)](https://arxiv.org/pdf/2608.10294) treats sign agreement, the single-pair shape of the oriented policy null.

I checked the premises attached to [Bibaut et al., Assumption 5](https://arxiv.org/pdf/2311.04657), [Wu and Mao, §4.2](https://arxiv.org/pdf/2504.20470), and [Zhang et al., Assumption 1](https://papers.nips.cc/paper_files/paper/2024/file/db48d94a42706019262ed8304fa658c5-Paper-Conference.pdf). They support the stated distinctions among a bridge equation, a common transition law, and conditional independence. Conditional independence of feedback and action given reward makes reward the source. None of these citations warrants an inference about actual user welfare from rejecting a marginal restriction.

My search found no direct derivation of the joint noisy-channel or unequal monotone rates from those results. This is a bounded literature assessment. The strongest contribution to defend is the simultaneous treatment of both unknown channels, the change in resolution under orientation, and exact finite identification.

## Added monotone result

For $s\le C t$ the common bank of $t+s$ signs works with $v=u/2-r/4$. When $|u|\ge r$, the slope lies between $1/4$ and $3/4$. At $u=0$ even the original $D$ is $r/8$. Thus a known increasing direction does not eliminate the source cost in this regime.

For $s\ge t$ I checked the following details in [orientation.tex](orientation.tex) and [endpoint.tex](endpoint.tex).

- For odd $k$, integration of $\min(k^2,z^{-2})$ and the sine bound up to $1/(2k)$ sandwich $|p_k(x)|$ between $\pi^{-2}\min(k|x|,1)$ and one. A pair with both intervals crossing zero gains a factor $k\asymp n/r$ in its small-signal term, at target degree $O(n)$ and source degree $O(r)$. Consistency across pairs needs a separate check. For $x=(0,1/2,1)$ and $y=(1/4,1/4,1/2)$, all pairs are valid yet $D_\uparrow=1/16$ and $G_\uparrow=1/8$.
- The feasible half-difference endpoint for a stochastic decoder is 1-Lipschitz in the fitted center. The exact max-row error is the sum of absolute center and half-difference errors. Fixing the true center is therefore optimal. On the active branch $R\le2p$ implies $|Q|\ge R f/2$. Complementing both channels handles the other endpoint.
- Near zero the window construction uses $d\asymp r\sqrt\chi$ and $l=O(1/\sqrt\chi)$. Hence $ld=O(r)$. At $v>256$ the product is bounded by $v(64/v)^{8d}16^d(v/256)^{4d}\le C v^{-3}$. The small-$v$ sum is bounded by the geometric series ending at 256. Half the smallest scale is at most $10B/r^2$. Full-box coefficient bounds use the extended interval for the window. Positivity is only needed at physical probabilities.
- For the mixed lower bound the gap product is $20\delta^2/(AB k)\le2\cdot10^{-7}/n^2$. Splitting each interpolation weight preserves its total absolute mass and reproduces centered odd powers by the factor $-\mu$. Degree $8n+1$ covers the mixed rectangle since $r(2k-1)+n\le7n$. In the two-stream expansion the other coordinate contributes at most $\exp(c_0^2 L)$ to an unmatched tail. The bound still fits $(100N)^{-2}$, including the case where just one budget is below the logarithmic cap.

These checks support the two terms $1/(tL_t^3)$ and $1/\sqrt{tsL_tL_s}$. The latter matters most when the two sign intervals can both contain zero.

## Exact identification and finite scores

For [finite.tex](finite.tex), the fair-action sign reduction retains $G$ at any binary baseline. Matching all sign products forces the displayed moment constraints. In the converse the mass on $w=1$ equals $\int z\,d\lambda$ and the remaining mass restores the source moments. A convergent sequence in the separating convex set has bounded measure mass by its zeroth coordinate, and bounded downward shift by its height. Compactness therefore gives closure. The separating normal must have strictly positive last coordinate because the set contains its top point at horizontal zero and extends downwards. This justifies the dual optimum without presuming a density.

The six-node witness gives $534247/8446684-1/16=25317/33786736>0$. For the degree-five majorant the right side of the key inequality equals $1-8z/(1+2\sqrt z)^2$. On $z\le1/3$ it is at least $1/(1+8z)$. On the rest it is at least $1/9$, which bounds the squared product on the left. The floor witness remains hidden conditional on the given source. I therefore accept the cutoff at $t=10$ for $s=2,3$ as a statement about exact population identification of the two-action $G$ loss. It gives no corresponding threshold for $D$, for a fixed roster, or for finite-sample power.

I independently substituted $a=x/(1+x)$ and $b=y/(1+y)$ into the expected score. With $d$ direct and $r$ product signs, the numerator factors for a positive direct sign, positive product sign and negative product sign are $1+2x$, $1+x+y+2xy$ and $1+x+y$. A negative direct sign contributes one. Clearing the binomial denominators and multiplying by $(1+x)^{32}(1+y)^{32}$ gives integer coefficient comparisons. In the swapped triangle subtract $x^2/[(1+x)^2(1+y)^2]$ for the loss. Continuity includes the missing edges at $a=1$ or $b=1$. This calculation uses the two saved tables directly and imports neither supplied Python module.

| $(t,s)$ | Coefficients checked | Null upper bound | Lower slack across both triangles | Hoeffding exponents at printed threshold and risk |
| --- | ---: | ---: | ---: | ---: |
| $(8,2)$ | 3,268 | $41722659401723/441750400000000$ | $0$ | $3.00000103,\ 3.14835472$ |
| $(18,4)$ | 4,840 | $263550609294223796118743/7089625215074304000000000$ | $-340941/169500800000000$ | $3.00000085,\ 3.12723604$ |

Both one-sided errors are below $e^{-3}<.05$ at $N=10{,}000$. Keeping the negative slack for the second table is necessary for the coefficient argument. The thresholds have little rounding headroom. Choose the allocation and table before seeing the panel. Selecting whichever test rejects would require a new error calculation. The reversed allocations have matching source moments and fixed targets under valid and hidden populations, so the comparison is meaningful. It does not optimize over all allocations.

## What I would still ask a journal author to establish

1. Keep the distinction between hidden population experiments, a worst-case roster, and an individual recommendation decision visible next to the main results. A rejection provides aggregate evidence. It supplies no procedure for finding whose recommendations to change.
2. Lead with one figure or table showing the three resolution regimes and the population floor, together with the exact finite allocation comparison. The finite scores are executable. The multivariate convolution is currently an existence argument with dimension-dependent constants.
3. Seek a separate check of the added orientation argument, particularly the endpoint part and the joint prior. Verify that any claims in a submission match the precise revision independently reviewed.

## Referee addendum on informative sources

These are my deductions from the proof, outside the reviewed statements. They distinguish full row rank and full column rank. An independent check would be appropriate before promoting the second result.

**A fixed informative target can retain the source obstruction.** Take two actions, four source categories, binary target success probabilities $5/8,3/8$, and
\[
r=\frac{a_t}{2}\sqrt{\frac{\eta}{d_t^2+\eta}},\qquad c=1/4-r,\qquad
P_{1,2}=(1/4,1/4,1/4,1/4)\ \pm\ (c,-c,u,-u)/2.
\]
Apply the source prior of §3 to $2u$. Every cell is at least $1/8$, and the smaller singular value is $\sqrt{c^2+u^2}>1/5$. The row variation is $c+|u|$. An indicator selecting the larger first-row probability in each of the two blocks gives average output $1/2$ and that full contrast. For $|u|\ge r$, shrink this indicator toward $1/2$ to reproduce the target. At $u=0$, $G=r$ and $D=r/2$ by contraction and the same indicator. Each source draw uses a fair choice of block and a sign with mean $2c$ or $2u$ respectively, flipped for the second action. Hence one bank sign of mean $2u$ per draw suffices for any adaptive design. This retains the $1/(tL_t)$ squared lower bound even with a known, fixed target and well-separated source rows.

**A fixed full column rank margin gives a different rate.** Suppose $K\ge m$ and every person under the null satisfies $\max_I|\det P_I|\ge\kappa$ for fixed $0<\kappa<1$, with $I$ ranging over $m$ rows. For the original losses the roster rate then reduces to $1/(bL_b^3)$ for $b=\min(t,s)$, with the usual population floor. This holds whether the margin is imposed on the alternatives too or left unrestricted. Here is a proof for review.

For every $I$ put $\Delta_I=\det P_I$ and $Z_I=\operatorname{adj}(P_I)Q_I$ (use $y_I$ for $G$). Include the inequality $\kappa^2-\sum_I\Delta_I^2\le0$. For each minor abbreviate its two quantities by $\Delta,Z$ and add the following entrywise polynomial inequalities.

- For $D$ take $\pm(PZ-\Delta Q)\le0$ and $-\Delta Z\le0$.
- For $G$ take $\pm(PZ-\Delta y)\le0$ and $\Delta(Z_i-Z_j)-\Delta^2\le0$ for all source indices $i,j$.

Under validity $Z=\Delta H$ or $Z=\Delta g$ with $\operatorname{osc}g\le1$. Every inequality holds for either sign and for zero determinant. Let $\epsilon$ be the largest positive part among all the polynomials. Then $F\le C_\kappa\epsilon$. If $\epsilon\ge\kappa^2/2$ this follows from boundedness. Otherwise some minor satisfies $\Delta^2\ge\kappa^2/(2\binom Km)$. The candidate $Z/\Delta$ has residual at most $\epsilon/|\Delta|$ per entry. For $D$ it has row sums one, and clipping negative entries and renormalizing changes each row by at most $2\ell\epsilon/\Delta^2$ in $\ell_1$. For $G$ the candidate has range at most $1+\epsilon/\Delta^2$. Clip to a unit interval starting at its minimum and absorb the minimum in the offset.

Use the §5 construction with both caps reduced to $b$, common width $w$ and degree parameter $d$. Choose $M$ bounding the Lipschitz constants of the finitely many polynomials $f$ on the expanded box. Reject if any pilot $f_0>Mw$, and retain terms with $f_0\ge-Mw$. On $\mathcal E$ the screen is safe under validity. For retained terms sum $T_d(1+f/(Mw))^2$. Since $-2Mw\le f\le2Mw$ throughout the box, the degree is $O(d)$ and the coefficient norm at most $\exp(Cd)$. The sum is bounded under validity and dominates $c_\kappa F^2/(w/d^2)^2$ on alternatives. The same validation argument applies.

For the converse use the binary symmetric two-row block with positive center $(1+\kappa)/2$. Add source basis rows for the remaining $m-2$ columns, giving those actions fair binary targets, and duplicate a block row for any extra actions. The selected determinant is $u$. Apply the one-sided prior to $u$ just above fixed $v$ with the alternative just below, or to $v$ just below fixed $u$ with the alternative just above. Multiply the support width by $(1-\kappa)/2$. The likelihood expansion of Lemma 3 still holds at this interior center, and its denominator $1-((1+\kappa)/2)^2$ absorbs the squared width factor. Both hypotheses keep $u\ge\kappa$. The contamination $v=1$ at the fixed source center gives the population floor.

For binary channels this also proves the same rates when $\operatorname{osc}y\ge\kappa$ is imposed on both hypotheses. Under validity $\operatorname{osc}x\ge\operatorname{osc}y$ and the largest absolute source minor is $\operatorname{osc}x$. The two one-sided lower constructions likewise keep $v\ge\kappa$. The four-category example shows why this implication alone does not settle the wider-source case.

## Reproducing the checks

I ran the supplied `verify.py` and `check_orientation.py` from the root uv environment on the revision above. The only inputs were the stated synthetic cases and the two integer tables. The orientation script checked 625 exact pairs and 346,150 numerical window points across scales. Its largest discrepancy over six mixed-moment checks was $1.33\cdot10^{-15}$. Floating-point agreement is a diagnostic. The proof controls all degrees and all physical probabilities.

| File | SHA-256 |
| --- | --- |
| `verify.py` | `8ff7bd645a9339704a03e1dceccece2537439205d59c68c024c6a8023ff57f84` |
| `check_orientation.py` | `6130852eb4f76f4b6fba879f053dd1c7ff30be75e0ebc78f2d41a50f15f9f00a` |
| `two_actions.py` | `02d38d328f039c4e3fb3fa5e3126043af8bd7b8fa384cac92d96b2dd41198949` |
| `weights8.txt` | `9153a74f630f799fa647fcaed6300fd5bebd379ca4988f8eff5448ea510b12fd` |
| `weights18.txt` | `b66bf79058bb32e4c82762375868a26dee86f43736eee9bfa64316707a975156` |
| Root `uv.lock` | `fbc425c3b20878cf3a87415e85d8bb7f6d1706337cb3c98e0dfe5e79531dab9f` |

Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1. The commands below reproduce the checks from the repository root with the indicated file versions and an existing environment.

```sh
uv run --locked --offline --no-sync python agents/before-learning/surrogates/verify.py
uv run --locked --offline --no-sync python agents/before-learning/surrogates/check_orientation.py
```

The following independent exact calculation also verifies the stochastic orientation reduction. It eliminates the intercept at fixed slope and minimizes the resulting linear envelope at its breakpoints. On the two-action grid with step $1/10$ all 14,641 fits agree with the branch formula. On the three-action grid with step $1/4$ all 15,625 satisfy the pair and determinant bounds. In 336 of those cases each pair alone fits but a common line fails.

<details>
<summary>Exact reproduction using the two score files and the standard library</summary>

```sh
uv run --locked --offline --no-sync python - <<'PY'
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

root = Path("agents/before-learning/surrogates")
def mul(x, y):
    z = Counter()
    for (i, j), a in x.items():
        for (k, l), b in y.items():
            z[i+k, j+l] += a*b
    return z

def power(x, n):
    out = {(0, 0): 1}
    for _ in range(n):
        out = mul(out, x)
    return out

def den(n, m):
    return {(i, j): comb(n, i)*comb(m, j) for i in range(n+1) for j in range(m+1)}

def bounds(t, s, transposed):
    d, r = (s, t) if transposed else (t, s)
    n, m = d+r+32, r+32
    a = {(0, 0): 1, (1, 0): 2}
    c = {(0, 0): 1, (1, 0): 1, (0, 1): 1}
    b = c | {(1, 1): 2}
    score = Counter()
    for i, j in product(range(d+1), range(r+1)):
        h, k = min(i, d-i), min(j, r-j)
        w = table[k][h] if transposed else table[h][k]
        factors = mul(power(a, i), mul(power(b, j), power(c, r-j)))
        for cell, z in factors.items():
            score[cell] += w*comb(d, i)*comb(r, j)*z
    numerator = mul(score, den(32, 32))
    scale = 2**(d+r)*10**8
    if transposed:
        for (i, j), z in den(n-2, m-2).items():
            numerator[i+2, j] -= z*scale
    vals = [F(numerator[cell], scale*z) for cell, z in den(n, m).items()]
    return min(vals), max(vals)

for t, s, theta, rho in [(8, 2, ".12929860", ".165"), (18, 4, ".05885952", ".081")]:
    rows = (root / f"weights{t}.txt").read_text().splitlines()
    table = [list(map(int, row.split())) for row in rows]
    low, high = bounds(t, s, False)
    slack = min(low, bounds(t, s, True)[0])
    span = F(max(map(max, table))-min(map(min, table)), 10**8)
    for gap in [F(theta)-high, F(rho)+slack-F(theta)]:
        assert gap > 0 and 20000*gap**2 >= 3*span**2
    print(t, high, slack)

for K, L in [(2, 10), (3, 4)]:
    pairs = list(combinations(range(K), 2))
    misses = 0
    for row in product(range(L+1), repeat=2*K):
        x, y = row[:K], row[K:]
        lines = [(0, 0)]
        for a, b in zip(x, y):
            lines += [(2*a, -2*b), (2*(L-a), 2*(b-L))]
        errors = []
        for i, j in pairs:
            u, v, p, q = x[i]-x[j], y[i]-y[j], x[i]+x[j], y[i]+y[j]
            lines += [(u, -v), (-u, v)]
            if q > p:
                u, v, p, q = -u, -v, 2*L-p, 2*L-q
            z = p*v-q*u
            errors.append(min(F(abs(v), 2), F(abs(z), 2*p)) if v*z > 0 else F(0))
        slopes = {F(0), F(1)}
        for (a, b), (c, d) in combinations(lines, 2):
            if a != c and 0 < (z := F(d-b, a-c)) < 1:
                slopes.add(z)
        fit = min(max(a*h+b for a, b in lines) for h in slopes)/2
        M = max([0]+[abs((x[i]-x[j])*(y[k]-y[j])-(x[k]-x[j])*(y[i]-y[j]))
                     for i, j, k in combinations(range(K), 3)])
        U, e = max(x)-min(x), max(errors)
        assert e <= fit <= e+F(U, 2) and (fit-e)*U <= M <= 4*U*fit
        misses += e == 0 and fit > 0
    print(K, (L+1)**(2*K), misses)
PY
```

</details>
