# Independent referee report on *Encoding a linear decision with abstention*

19 December 2026. I read the manuscript and its seven TeX inputs before consulting the papers. I did not consult earlier reviews. This report concerns the six-bit draft at local HEAD 5e64b49 with untracked manuscript files. SHA-256 prefixes are 6dd60234fc55 (main), 0b3c9f0aa41a (local), 03e1423ea2e9 (lower), 1c12234b9936 (upper), b52910f80520 (finite), 06eb9e15a90d (margin), 88aec7067bfc (rearrangement), and a2caaa3aace4 (references). The checks are analytic.

## Decision

**Weak accept, minor revisions.** I found no fatal defect in either the two-budget theorem or the finite counterexample. The latter contradicts the dimension-uniform reading which the ITCS text itself explicitly motivates. For learning theory the most consequential result is the worst finite halfspace container bound. For coding the most substantial technical step is the joint converse allowing different abstention probabilities across messages.

I would ask for three edits before publication.

1. Retain the restriction to the named public versions and the journal caveat. Clarify the two definitions of heaviness below. The counterexample does not adjudicate the communication or private learning problems themselves.
2. Give the five-bit estimate below. It uses the existing code and even the shorter converse. The global plane remains valuable for the stronger numerical lower bound.
3. Credit the continuous one-sided obstruction to Biton et al., as the finite section does. The finite transfer is short once that obstruction is available. Emphasize its uniform weights, arbitrary containers, growing dimension, and polynomial-size variant. I would reject a novelty claim for the continuous one-sided lower bound alone.

## Did the finite example change the problem?

**No.** I checked the printed statements directly.

| Source | Check and implication |
|---|---|
| [Dutta, Ghosh and Moran, ITCS 2022, pp. 59:2 and 59:5–6](https://drops.dagstuhl.de/storage/00lipics/lipics-vol215-itcs2022/LIPIcs.ITCS.2022.59/LIPIcs.ITCS.2022.59.pdf#page=5) | Theorem 3 permits arbitrary subsets of the finite ground set, requires containment, and budgets excess against the full cardinality. Corollary 5 counts endpoints. Corollary 6 includes a uniform atomic law. The text fixes the tolerance while varying the dimension and gives a coefficient below 7.03 in the bracketing exponent. A dimension-independent coefficient is a fair target. |
| [Full version, pp. 2, 5, 9, 11 and 18](https://arxiv.org/pdf/2111.10048v1#page=18) | Theorem 2.3 and Corollaries 2.5–2.6 make the same claims. The proof headed “Proof of Theorem 2.5” invokes Theorem 3.7 to bound $M^*(1/2)$ by $O(2^{5p/2})$. Even its restriction to the full ground set fails. The obstruction precludes a dimension-independent base $C$ in Theorem 3.7 at the stated heaviness. |
| [Mustafa and Ray, pp. 2, 3, 7–8](https://lipn.fr/~mustafa/Research/Papers/macbeath_journal.pdf#page=8) | Theorem 3(a) gives an asymptotic in the tolerance. Its proof uses a shallow cutting and explicitly obtains a subset of size at least $\varepsilon n/2$. DGM use $\lvert R\rvert/2$ in a range $R$ of size at least $\varepsilon n$. These agree on the half-size ranges used here. The size estimate still hides dimension dependence. Avoid suggesting that the original proof gives no explicit subset size. |
| [Braverman, Kol, Moran and Saxena, COLT 2021, Theorem 3 and discussion](https://proceedings.mlr.press/v134/braverman21a/braverman21a.pdf#page=5) | The upper bound has $p/\eta$ in the base. The authors ask about matching the symmetric-difference cover bound. The finite lower bound answers that question negatively. For affine traces the complementary containers at tolerance $\eta/2$ give both endpoints. A small threshold shift deals with ties on a finite set. |
| [Haghifam et al., Lemma 4.5, Remark 4.6 and Algorithm 3](https://arxiv.org/pdf/2611.03599v1#page=29) | The constant is explicitly universal. The menu at tolerance $1/4$ keeps sets of size at most $3n/4$. The weaker counterexample contradicts that universal menu guarantee. It does not prove that a hard set is reached by the algorithm. |

**Independent reconstruction.** Let $A_C$ be the closure of tie-free normals served by $C$. It is enough to cover almost every normal. On the antipodal sample every such trace has exactly half the points, with complementary trace at the opposite normal. Thus a container with excess $\eta$ has mass at most $1/2+\eta$. An inner Mnet witness of at least one quarter of the ground set gives, by complementation, a container of mass at most $3/4$ for the opposite trace.

The rounded allocation has total variation at most $K/(2n)$. No zero-mass cell receives a point. Each occupied cell has enough distinct points after finitely many forbidden points and antipodes are removed. A common random sign preserves angular distances and makes the discrete law uniform on $2n$ distinct points. For the coupling in [the finite proof](sphere-finite.tex#L98), a successful pair with $Y\in A_C^{<\pi/2-\gamma}$ necessarily has $Z\in C$. Strict inequality survives passage from the closure to an actual served normal. Consequently, for each $C$ separately,

$$
 F(\min\{\pi,t+\pi/2-\gamma\})\le |C|/|X|+\xi,
 \qquad F(t)=\sigma(A_C)>0.
$$

This deterministic probability inequality incurs no union over coupling failures. At $\xi=\eta$, inversion gives $t\le\gamma+r(4\eta)\le21\eta/\sqrt p$. At $\xi=1/64$ and mass $3/4$, Markov applied to $Y_1^2$ yields $t\le\gamma+\arcsin(3/\sqrt p)\le6/\sqrt p$ for $p\ge16$. Summing cap masses proves both claims. The second bound may be vacuous at small dimensions, which has no bearing on an absolute exponent as $p\to\infty$.

In [the block corollary](sphere-finite.tex#L149), equal block sizes make global excess the mean local excess. At least half the blocks meet the doubled tolerance. Even if that subset depends on the normal, a union bound over at most $2^g$ choices followed by independence suffices. The product prior on tested normals is legitimate under a universal containment requirement. The point count is at most $g\exp(\tfrac12d\ln d+O(d))$, and the log lower bound is $\Omega(gd\ln d)$. Both rates follow.

## Prior coverage and corrections

[Biton et al., Theorem IV.10 and proof](https://arxiv.org/pdf/2611.20132v1#page=7) already give the continuous one-sided state lower bound. Set their stored set size to one, angular threshold to $\pi/2$, and conditional false-positive rate to $2\eta$. Their allowable accepted mass becomes $1/2+\eta$, their maximal normal mass becomes $F(r(2\eta))$, and their state-count argument gives its reciprocal. The small-volume assumption in their later simplification is unnecessary here. Their queries are uniform on the continuous sphere. Finite storage there is a different quantifier from finite query support here.

[Ingber, Courtade and Weissman, equations (80)–(81)](https://arxiv.org/pdf/1307.6609v1#page=20) and [Steiner et al., Theorem 5](https://arxiv.org/pdf/1404.5173v2#page=11) supply close precedents for spherical enlargement and finite-length converses under a no-miss condition. [Zhang and Chaudhuri, Lemma 14](https://arxiv.org/pdf/1407.2657v2#page=22) bound abstention on a disagreement ball. None of these statements gives the joint two-budget message-size bound.

I checked the [official proceedings record](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITCS.2022.59), [arXiv history](https://arxiv.org/abs/2111.10048), [Ghosh's publications](https://sites.google.com/site/homepagearijitghosh/papersbyyear), [Moran's publications](https://shaymrn.cs.technion.ac.il/publications.html), [Dutta's institutional listing](https://mimuw.edu.pl/en/publications/person/380483/), and [Cambridge FirstView](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/firstview). Ghosh records acceptance at *Combinatorics, Probability and Computing* in 2026. The public arXiv history showed only v1. I also searched by exact title with correction, erratum and counterexample, and searched the full-text literature for halfspace containers, bracketing lower bounds, Mnets, and sphere-based communication with abstention. I did not locate a public correction, a verifiable journal text, or an earlier result giving the finite lower bound in these quantifiers. This search cannot establish priority or the contents of an accepted revision. A journal version would warrant rechecking the attribution.

## Proof audit of the coding theorem

**Polarization and cell reduction.** In [the appendix](sphere-rearrangement.tex#L21) the admissible Lipschitz pairs are compact. Uniform convergence preserves value laws, and the bounded kernel gives continuity of the objective even with a jump at zero. Sorting the two reflected values preserves the Lipschitz bound on each closed hemisphere. Splitting a shortest arc at the plane proves the cross-hemisphere bound. The four-point comparison has sign given by the difference between the same-side and crossed kernel weights. The secondary objective increases strictly for any strict inversion of heights, since an open set of reflected pairs inherits that inversion. Continuity then forces equality on a latitude. Nested caps give the stated $L^1$ contraction. The neighborhood argument has the correct kernel threshold $-\cos d$. If the sum of radii exceeds $\pi$, one can still choose smaller interior radii whose sum lies in $(\pi-d,\pi)$.

In [the cell lemma](sphere-lower.tex#L14), the two rearrangements share the same north cap. Opposite answer caps can be used simultaneously because their total mass is at most one. For a normal cap larger than a hemisphere, subtracting the reflected smaller cap from the full-sphere error preserves the required monotonicity. Convexity of the integrated polar error therefore justifies equal answer masses. Conditioning first on all seeds leaves the two uniform inputs independent. Zero-mass messages disappear only after that conditioning.

**Curvature and support.** I recomputed the Schur complement in [the small-cap lemma](sphere-lower.tex#L58). With $z=\cot t\tan r$, differentiation of the marginal error gives $\Psi_{tb}/\Psi_{bb}=z_t/z_b$. Substitution yields

$$
 \frac{\Psi_{tb}^2/\Psi_{bb}-\Psi_{tt}}{\Psi_t}
 = \frac{m\sin^2 r}{\sin t\cos t}.
$$

The change of variables $q=1/F(t)$ contributes $2F'/F-m\cot t$. After subtracting the last display, the coefficient is at least $2\cot t$ for $t\le\pi/4$. The latitude density diverges at an endpoint when $p=3$, but the two first derivatives of the loss still tend to zero at contact. Convex extension across the zero region only uses these first derivatives. Averaging $g(q/s,b)$ preserves joint convexity.

The [global extension](sphere-lower.tex#L141) has slope $F(t)(\delta-\Psi(t,\varepsilon))<0$. At $\varepsilon=0$ the right band derivative follows by dominated convergence and equals $-1/2$. The same domination holds when $q$ varies near the support point, justifying a supporting plane at the boundary. The tail comparison uses monotonicity of $F(s)/\tan s$ up to $\pi/4$. Cauchy–Schwarz applies on $Y>z$ with factors $\sqrt{W/Y}$ and $\sqrt{YW}$. Integration by parts is valid at $p=3$ because the boundary term vanishes and the derivative singularity is integrable. The final upper estimate for $\Psi/B+\varepsilon$ is below $0.264<0.3$. This controls even a large cell abstaining on almost all queries.

The limit from positive error is legitimate even at $\varepsilon=1/64$ because the support argument only needs $\delta+\varepsilon/2\le1/64$ and $\varepsilon\le1/64$. The factor $e$ has the correct direction from $\mathbb E\ln F(T)=\ln F(t_*)-1$. Clipping loses at most $1/64$ in the normalized lower bound. No assumption of pointwise zero error is needed.

**Achievability.** In [the multigroup argument](sphere-upper.tex#L37), the nonincreasing projected-coordinate density makes its quantile convex, so growing both budgets gives the stated scaling direction. The reverse comparison uses the small-band density and a larger angular dilation. The fallback always places its loss on a sufficiently large budget. The common loss multiplier works even with a zero budget and permits fixing a codebook for the average criterion. The stated alphabet coefficient is below $15.747$, and $\lceil\log_2(16e)\rceil=6$. The deterministic cover pays its extra density only for per-direction guarantees. In [the margin section](sphere-margin.tex#L32) counting a shell of thickness $O(\rho)$ gives exponent $p-1$. Conditioning on an independent query is essential to the projection tail.

### Recommended five-bit bound without a new construction

The [final count](sphere-upper.tex#L124) discards enough to cost a bit. Keep every parameter. By the first three terms of the binomial expansion,

$$
 \alpha^p\ge1+2+2(p-1)/p\ge13/3.
$$

Thus $F(\theta_{j+1})/F(\theta_j)\ge\sqrt{13/3}$ whenever both groups exist. Also $n_jF(\theta_j)\le\ln32+1/2$, since every group radius is below $\pi/4$. The reserve costs at most $F(\tau)\le1/2$. The code size satisfies

$$
 MF(\tau)\le\frac12+
 \frac{e^{1/3}(\ln32+1/2)}{1-\sqrt{3/13}}<11.152.
$$

Even the clipped converse gives $M_{\rm pub} F(\tau)\ge1/e-1/64$. The ratio is below $31.66<32$, so rounding the two logarithms up leaves at most **five bits**. With the full supporting plane the ratio is below $30.32$. These are bounds on the width of an interval containing the optimal bit length.

### Appendix. Optional four-bit candidate

This variant changes a group parameter and relies on the full supporting plane. I checked the inequalities below analytically and evaluated the scalar constants. I did not review a revised manuscript implementing it. Five bits is the simpler recommendation.

Keep $\lambda,\alpha,L$, replace 32 by 26 in the group sizes, and take $D=1.01$, $c=(1+D(\beta-1))^D$ in the reverse scaling argument. Since $\cos^m r\ge1-25/(2\cdot64^2)>1/D$ throughout the band, $k(\varepsilon)\le c^{1/D}k(\lambda\varepsilon)$. For $x\le c\theta_0<\pi/32$, $x\cot x\ge\cos x\ge1/D$, giving the requisite sine inequality and $F(\theta_0)\ge e^{-D^2/12}F(\tau)$. The expected loss multiplier is at most $1-1/(12p)+6/(73p)+7/15^{p+1}<1$.

Adjacent cap ratios are at least $2.59$. For $p\ge4$ integrate the log-cap derivative to get $\alpha^{(p-1)\pi/4}\ge(3/2)^{3\pi/4}>2.59$. Monotonicity follows from $\ln(1+2/p)\ge2/(p+2)$. For $p=3$, $F(t)=\sin^2(t/2)$ gives the lower bound $(25/9)(1-\pi^2/192)>2.63$ by the cubic sine bound. Since $\ln\alpha\ge1/p$, total rounding and reserve cost is at most

$$
 (L+1)F(\tau)\le(p\ln(1/a)+2)(\pi a)^{p-1}
 \le(3\ln64+2)(\pi/64)^2<0.035 .
$$

The middle expression increases in $a$ on the allowed interval and decreases in integer $p\ge3$. Hence the candidate normalized upper bound is $0.035+e^{D^2/12}\ln26/(1-1/2.59)<5.814<16/e$.
