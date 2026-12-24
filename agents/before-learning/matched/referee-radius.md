# Independent review of replacement and its attainable gain

I reviewed [Parts II, III, V and VI of the spectrum report](referee-spectrum.md) at `4d58253`, blob `e18b63c312c4f4bb39e56f82fef3bbfce7d19014`. I checked the experiment against [onset.tex](onset.tex), [marginal.tex](marginal.tex), [learning.tex](learning.tex) and the [earlier extension](referee-learning.md). I separately assessed two subsequent proposals for estimating the operational quantity. The active-law refinement below is my own calculation.

**Verdict.** The stated fixed-law minimax orders and depth thresholds survive review. The main publication risk is conflating three targets. I would ask for a major revision if a manuscript said that estimating the value of the best replacement was harder than learning one. I would support the mathematical claim below with the stated qualifications.

## The comparison I would defend

Fix $m\ge2$, $p=m-1$, $d=\binom nm$, and take $n$ sufficiently large. Each fresh person supplies a static table with item-exchangeable report law $P$. Conditional outcomes may depend arbitrarily on all reports. In particular, the joint law need not be item-exchangeable. Write $s$ for label counts, $A=\prod_i s_i$, and let $c$ range over the uniform-replacement cycles in [the baseline result](onset.tex). Write $q_c(x)$ for the vector of final item probability changes. Distinguish

$$
 V(P,Q)=\max_c \mathbb E_{P,Q}\langle q_c(X),Y\rangle,\qquad
 \Phi(P)=\sup_{Q= \mathcal L(Y\mid X)}V(P,Q),\qquad
 R(P)=\frac{\sqrt n}{d}\mathbb E_P\sqrt A .
$$

Here $\Phi(P)\asymp_m R(P)$ under the all-label outcome convention. There is also an exact interpretation,

$$
 \Phi(P)=\max_c\mathbb E_P\frac{\|q_c(X)\|_1}{2}.
$$

For fixed $c$, set $Y_j=\mathbf1\{q_{c,j}(X)>0\}$ and use zero total mass. This is the largest total variation distance from the baseline in the joint law of the complete report table and final identity. A single permitted label restricts the sum to that label by within-label balance.

I also checked the shorter all-label capacity proof in [the new geometry draft](../radius/geometry.tex). For each histogram, prescribing a star rooted at a most frequent label shows that the expected number $J$ of nonzero minors is at least a constant times $A/n$. The deterministic upper bound $J\le mA/n$ then gives $\mathbb E\sqrt J\gtrsim_m\sqrt{A/n}$ by $\sqrt J\ge J/\sqrt{mA/n}$ when active. Averaging over random cycles independent of the histogram produces one common decision. The binary cyclic formula follows from vertex maximization of the rowwise convex expectation and simultaneous realization of the row optima.

On the common class $A>0$ almost surely, with $P$ unknown and all outcome labels allowed, the following statements hold.

* Reading $m$ distinct items and just the last outcome per person suffices for expected regret at most $\eta R(P)$, uniformly in $P,Q$, at $N\asymp_{m,\eta}(d^2/n)\sqrt{d/n}$ people for sufficiently small fixed $\eta>0$. This order is necessary. Even unlimited people at depth $m-1$ cannot attain that guarantee.
* A fixed multiplicative approximation to $R(P)$ uniformly requires order $\sqrt n$ reads per person given exact report marginals, and order $n/\log n$ with a polynomial number of people. The same holds for $\Phi(P)$ at large enough fixed factors by Part II alone. The operational approximation argument below covers **every fixed factor greater than one**. The finite-sample sufficiency holds even at the decision budget just displayed.
* This is a depth constraint on each record. For the analytic radius, complete tables from $\Theta_{m,L}(\sqrt{d/n})$ people suffice at any fixed factor $L>1$. Indeed $f=\sqrt A$ lies between $\sqrt{n-m+1}$ and $\sqrt d$, so $\operatorname{Var} f\le\sqrt d\,\mathbb E f$. The rare balanced mixture in Part VI gives the converse. A design permitting a small deeply measured subgroup changes the resource comparison substantially.

The single estimator using $V_*$ in Part II is enough for the first upper bound. The expected uniform objective error over the replacement box is at most $C_m\sqrt{\mathbb E A/N}$. Apply $\mathbb E A\le\sqrt d\,\mathbb E\sqrt A$ and $\mathbb E\sqrt A\gtrsim_m\sqrt n$. Taking the empirical maximum also estimates $V(P,Q)$ to the same additive accuracy. For necessity the balanced mixture of mass $\sqrt{n/d}$ gives every $R_a\asymp_m n/d$ and every $P_a\asymp_m\sqrt{n/d}$. The lower bound of Part II then gives precisely the stated crossover.

A guarantee relative to $V(P,Q)$ itself would be false. At any fixed active histogram with a nonzero Part II tilt, reverse all signs and let the tilt size tend to zero. Both oracles have the same positive value $v$, every decision has opposite values in the two worlds, and the data laws approach one another in total variation at every finite budget. The mean regret divided by $v$ is at least one minus that distance. Conversely, if the actual outcome law were known to satisfy $V\ge\delta\Phi$ for fixed $\delta>0$, estimating $V$ sufficiently accurately in units of $R$ would already bound $\Phi$ to factors depending on $\delta$. The hard report-law pairs can have common fair outcomes and $V=0$. They isolate uncertainty about the maximum hidden discrepancy.

**A lower bound with positive actual gains.** Fix the requested factor $L>1$. Take a hard pair with $\Phi_{\rm high}\ge4L^2\Phi_{\rm low}>0$, available by choosing the fixed separation in Part VI large enough. Start with fair independent outcomes in both worlds. Into each insert the same component with probability $\theta=1/(4L^2)$, drawing the high report law and its maximizing outcome law. The high report law is unchanged and the new low $\Phi$ is at most $\Phi_{\rm high}/(2L^2)$ by convexity. Both actual oracles equal $\theta\Phi_{\rm high}$. For each fixed history and adaptive policy the inserted component has the same record law in both worlds. The residual components add no information through their independent outcomes. Consequently the marginal equality and the total variation bounds for the original report-only comparison still apply, even if every queried outcome is visible. This proves the depth claims under a known positive lower fraction depending on $L$. It is consistent with the loose upper bracket above.

## Part II audit

**Upper bounds.** In the gate-$a$ slice, conditioning on $X_j=a$ leaves counts $s-e_a$, with product $A'=A(s_a-1)/s_a$ on active tables. The slice remains a cycle on the other $n-1$ items. The conditional second moment and $\sum_j\|c_j\|_2^2=m\|c\|_2^2$ give the displayed bound, including the factor $s_a/n$. At $s_a=1$ use balance directly. On inactive histograms the change vanishes, although an off-diagonal event $E_{ab}$ can have positive probability. One must minimize the **unconditional** event probabilities in the statistical terms. The two-histogram example at $m=5$ has the stated exponents.

The $m$ multiplier in $V_{ab}$ cancels $p!/m!$ upon ordering an $m$-set. The signed omitted-column representations agree against every cycle, even though their entries and variances differ. The nonnegative bandit loss uses disjoint terminal labels, and its offset is independent of the signed set by item exchangeability. The pilot for the singleton omission and the pilot for its free-discovery step size should be separate. For all labels, a fixed number of candidates suffices. In the range $NP_\Delta>d$, one component has $P_a\gtrsim_m P_\Delta$ and $R_a\gtrsim_m\sqrt{n/d}\,P_\Delta$. Even the latter bound absorbs the replacement validation cost $\sqrt{P_\Delta/N}$. When $NP_\Delta\le d$, the unconditional radius bounds suffice for every output. These are analyses by cases of a procedure that can be run without knowing $P$.

**Lower bounds.** The most substantial step is making the signs attainable simultaneously under one fixed report law. At each unordered-pair realization the spanning-tree injection counts at most $mA/n$ nonzero minors. Thus the desired moment vector has norm at most $\sqrt m\,\tau$. The support-function proof in [learning.tex](learning.tex) covers unequal entries and zero entries. Odd projection in every group is essential, since arbitrary bounded functions with just the specified moments could leak information through shorter paths. The underlying norm inequality is classical. [Núñez-Alarcón and Serrano-Rodríguez, Theorems 3.1 and 3.4](https://arxiv.org/pdf/1704.01029#page=10)

After fixing one probe in each group, order them by group. In the determinant of selected rows minus mate rows, every term with two or more mates integrates to zero by swapping those mates. The remaining mean is the signed barycentric coordinate of the missing label $b$. Each prefix order has probability $P(E_{ab}\mid s)/p!$. Multiplying by the remaining fraction $(s_b-\mathbf1\{a=b\})/(n-m)$ gives $AK_a/(md\,p!)$ for that order. This also holds when $A=0$ because a possible omitted label must then have zero remaining copies. Average over $s$ before dividing by the word probability. The bias magnitude is $L/P_{ab}$ on supported informative paths and zero otherwise. A zero $P_a$ forces zero radii. There are $2^m$ face entries per block with opposite orientations in each slot, so every block separately obeys the boundary condition and all are disjoint in face support.

**Adaptive likelihood.** Conditional on prior people and fixed learner randomness, a particular identity/report path imposes only the reported labels. There are no earlier outcome measurements on this person. Thus the record law up to the final coin is common to the alternatives at the same history. Its ordered reports follow the urn law even when the next identity depends on all previous reports. The replacement divergence to the fair reference is bounded by $C L^2\sum_b P_{ab}^{-1}$ per person. In free discovery sum reverse divergences under the reference, since a realized list hits at most one target. Precommitment permits the forward sum with the same bound.

For matched training, make explicit that the cap $2/(n)_m$ applies after averaging the learner's tape conditional on the public history of identities, reports and outcomes. The likelihood for a fixed tape and public history factors into a tape-consistency indicator and the population likelihood of the specified observations along the specified actions. Thus the conditional law of the tape given the public history is common across alternatives, even with a shared seed. Applying the cap on the informative prefixes and counting $2^m p!$ orders gives the extra factor $O_m(1/d)$ per specified target in forward divergence. Conditioning the cap on the full tape would fail. For fewer than $m$ complete entries, flipping a missing group's signs takes all queried terminal means to their simultaneous opposites. This justifies the two-world argument even with several measured outcomes. It gives no many-sign information bound for a deeper protocol with several outcomes.

## Part V and the active-class boundary

The falling factorial word probabilities span the degree filtration. The separating hyperplane for the box $[f,Cf]$ has zero total mass because constants lie in the polynomial space. Its minimizing corner yields the desired ratio violation, also when the denominator is zero. With $n>m$, interpolation on each zero face works through degree $n$ and on $s_a=1$ through degree $n-1$. The exceptional $k=n$ needs no divisibility claim. The Part II example uses $n=mu$ and the interpolation basis evaluated at nonintegral $s_i/u$ via falling factorials. Its signed measure has exactly the claimed active support and ratio. Its two laws generally include inactive histograms.

The grid argument for $k^2\le(M-1)/2$ is valid with the ceiling in Part V. Moving from a grid maximizer to $\lceil(M-1)/(8k^2)\rceil$ when necessary costs distance at most $(M-1)/(8k^2)$ because the maximizer starts at an integer at least one. The Chebyshev integrand is polynomial after division. Interpolation at finitely many nonnegative nodes justifies integration of its coefficients. The shifted variant only needs its relative bound on $[1,n]$ and extends polynomially to zero. For the exact-depth appendix I checked the integral by the substitution $y=\sqrt{x(b+x)}$, the reflected odd gated difference $-d_0 B_{d_0-1}(1)$ and the decreasing even ratios $B_j(1)/B_j(0)$. The special cases $n=m+1$ and odd $n$ at $m=2$ are needed. These exact depths concern the analytic parameters over all laws.

**A sharper distinction for active laws.** The whole ambiguity curve from Part V would be wrong on the active class. For example, at $m=k=2$ write $a=\sqrt{n-1}$ and $b=\sqrt{\lfloor n^2/4\rfloor}$. The quadratic $(A+ab)/(2\sqrt{ab})$ sandwiches $\sqrt A$ within $(a+b)/(2\sqrt{ab})=O(n^{1/4})$ on active histograms. The all-law order there is $\sqrt n$.

In fact for $k\ge h$ with $h=m$ or $m+1$ as in Part V, the active analogue for the analytic parameter obeys

$$
 C_k^{\rm active}\asymp_m 1\vee(\sqrt n/k)^{p/2}.
$$

For the upper bound take $\ell=\lfloor(k-\deg W)/m\rfloor$, $v=n/\ell^2$ and use the Part V polynomial
$W\prod_i(s_i+\sqrt v)\Pi_\ell(s_i)$. Relative to $\sqrt x$ each factor is comparable to $(x+\sqrt v)/\sqrt{x(x+v)}$. For $x\ge1$ this is bounded above by two and below by a constant times $\min(1,v^{-1/4})$, splitting at $x=v$ and using $x+\sqrt v\ge2\sqrt{x\sqrt v}$. The largest count contributes a constant depending only on $m$. Rescale.

For the converse put $M=\lfloor n/(2p)\rfloor$. Suppose $\sqrt z\le Q(z)\le C\sqrt z$ on integers $1,\ldots,M$ with degree at most $k$. The polynomial $(Q(z)-Q(1))/(z-1)$ is bounded in absolute value by $O(C/\sqrt z)$ on $2,\ldots,M$. The same grid move applied to its absolute maximum gives a uniform grid bound $O(Ck/\sqrt M)$ for $k^2\le(M-2)/2$. Evaluating $Q$ at $z=\lceil\sqrt M/k\rceil$ now forces $C\gtrsim(M/k^2)^{1/4}$. Otherwise the constant lower bound suffices. By the same finite duality take two one-dimensional laws matching moments through $k$ with that order of ratio. Draw $p$ independent copies from each respective law and append $n-\sum_i z_i$. All moments through $k$ still agree since the last coordinate is affine. The last count is in $[n/2,n]$, so its square root and any gate placed there vary by bounded factors. The other $p$ factors multiply the ratios. This proves the order and explains why both classes have the same fixed-factor threshold. No claim about $k<h$ on active laws is needed.

## Part VI and two proposed refinements

The uniform histogram reference measure, the adjoint by Pólya reinforcement and the product formula for $\beta_j$ are consistent. A degree-$r$ lift costs $\beta_r^{-1/2}$ in normalized $L^2$ norm. A density difference annihilating the first $r$ degrees contracts by at most $\sqrt{\beta_{r+1}}$. Use the full simplex as reference even when the actual population is supported on active histograms. These two steps control coefficients without any bound on raw monomial coefficients of the Chebyshev approximation. The active line in Part VI gives any fixed separation, with the gate last. For a two-sided factor $L$ one needs a ratio exceeding $L^2$ for disjoint acceptance intervals. The term $n^{p/2}$ from a rare balanced histogram and $n^{-p/2}\exp(c n/k)$ from attenuation combine by the geometric mean to give $\exp(c'n/k)$ as well. At $k>n/2$ the former bound suffices. The two cutoffs around $\sqrt n$ can have different constants.

In the all-label case retain $\|U\|_2\lesssim_m n^{m/2}$. Then $N\ge C n^{2m-2}\exp(C n/k)$ suffices, improving the displayed coarse polynomial prefactor. This already proves sufficiency at the decision budget for $k\ge C' n/\log n$, since the decision exponent $(5m-3)/2$ exceeds $2m-2$ by $(m+1)/2$. Merely saying that *some* polynomial suffices would leave this same-budget comparison open.

### Estimating the actual maximal discrepancy

I checked the proposed angular approximation separately. Define
$F_c(s)=d\,\mathbb E_s\|q_c(X)\|_1/(2\sqrt n)$.
Jointly shuffle two aligned tables with maximal common copies per label. For the all-distinct oriented indicators $h_F$ of the earlier extension, every common transversal has equal signs. Hence
$$
 \mathbb E(h_F(X)-h_F(X'))^2
 \le 2[A(s)+A(t)-2A(s\wedge t)]/d .
$$
The second moment of the difference of centered minors has the same cycle-space scalar calculation because the coupling is jointly exchangeable. Apply it to each slice $c_j$ and sum by Cauchy. This yields $F_c\lesssim_m\sqrt A$ and
$|F_c(s)-F_c(t)|\lesssim_m\sqrt{A(s)+A(t)-2A(s\wedge t)}$.
For $D=\|\sqrt s-\sqrt t\|_\infty\le1$ on active histograms the last bound is $O_m(\sqrt{A(s)}\sqrt D)$. Also $\sqrt{A(s)/A(t)}\le(1+D)^m$ for arbitrary $D$.

Extend $F_c/A$ to the cube using a nearest active histogram in the square-root metric, breaking ties independently of $c$. Use $z_i=n\sin^2(\theta_i/2)$ and convolve on the full torus with the product of normalized kernels $[\sin(\ell u/2)/\sin(u/2)]^{2b}$ for an integer $b$ satisfying $2b>m+1$. The displacement to the selected histogram from a starting active $s$ is at most $\sqrt n\|u\|_\infty$ by nearest choice. Each kernel has moments of orders $a=1/2,m$ bounded by $C_b\ell^{-a}$, by bounding the absolute unnormalized ratio by $\min(\ell,\pi/|u|)$ and integrating its power on $|u|\le1/\ell$ for a lower bound on the normalization. Evenness in each coordinate makes the convolution a polynomial in $z$ of degree at most $mb(\ell-1)$. Multiply by $A$. For $D\le1$, the two preceding product and increment bounds give
$\sqrt{A(s)}|F_c(t)/A(t)-F_c(s)/A(s)|\lesssim_m\sqrt D$. For $D>1$ the same left side is $O_m(D^m)$. Thus the approximation error divided by $\sqrt{A(s)}$ is at most
$C_m[(\sqrt n/\ell)^{1/2}+(\sqrt n/\ell)^m]$ for fixed suitable $b$, and the polynomial vanishes off active histograms. Taking $\ell=C_{m,\epsilon}\sqrt n$ rounded up suffices.

For a gate set $r=s-e_a$ and
$T_c(r)=d\sum_j\mathbb E_r^{(j)}|\langle c_j,\psi\rangle|/(2\sqrt n)$
on the $n-1$ remaining items. The same bounds hold for $T_c$ up to a factor $\sqrt{d/\binom{n-1}m}$. If its approximant is $A(r)P_c(r)$, the gated approximant is $A(s)(s_a-1)P_c(s-e_a)/n$, since the conditional prefactor is $s_a/n$. It vanishes when $s_a\le1$, with error at most $\sqrt2\epsilon K_a\sqrt A$ elsewhere.

The empirical density of $k$-histograms has expected squared error in normalized $L^2$ at most $\binom{k+m-1}{m-1}/N$. Pair this **one** error with the norm bound for every lifted approximant to get uniform control over $c$. The approximants can be chosen continuously in $c$ by the fixed nearest selection. Maximizing is legitimate over the compact cycle set. Alternatively project the empirical histogram vector in Euclidean distance onto the convex hull of hypergeometric columns and evaluate $\Phi$ at any attaining mixture. Nonexpansivity controls the observable error. The two approximation errors are proportional to $\epsilon(R(P)+R(\widehat P))$, absorbed using $\Phi\gtrsim_m R$. This argument establishes a finite information bound, without a practical optimization guarantee.

### Sharper sample bound by thinning on active tables with all outcomes allowed

The later proposal also checks out provided the pilot, cutoff and output cells are defined precisely. It gives, for fixed factor and $k\ge C\sqrt n$,
$$
 c\left(n^{p/2}+e^{c n/k}\right)
 \le N_*(n,k)\le C\left(n^{p/2}+e^{C n/k}\right)
$$
for $\Phi$, with constants allowed to depend on $m$ and the factor. The lower argument above uses arbitrarily large fixed separations in $R$ to absorb the comparison constants. Here are the checks needed for the sharper upper bound.

1. Write $H_c=F_c/\sqrt A$. The coupling bound with $\Delta=\|\log s-\log t\|_\infty\le1$ gives $|H_c(s)-H_c(t)|\le C_m\sqrt\Delta$ directly by bounding the product ratios. Boundedness covers $\Delta>1$. Extend by the infimum of $H_c(t)+C_m\sqrt\Delta$ over active $t$ and clip to the common range. This gives a bounded extension on $[1,n]^m$, continuous in $c$.
2. Independently mark each item in two masks with probability $q=k/(4n)$, reusing any overlap. Pilot and validation counts $Z_i,W_i$ are independent binomials given $s$ **before** censoring. If the union exceeds $k$, output zero for that person. Analyze the uncensored bounded score first and subtract the overflow error. The union has mean at most $k/2$ and upper tail $\exp(-c k)$.
3. Put $M=K/q^2$. Classify $Z_i\le qM/3$ as small. With failure probability at most $C_m\exp(-c_\eta K/q)$, each count below $M/8$ is small and all counts at least $M/8$ have $Z_i/q$ within relative tolerance $\eta$. Thus every small true count on this event is at most $M$. Geometrically round large estimates, clipped to $[1,n]$, with fixed sufficiently fine ratio. The extension permits inconsistent rounded totals. Choose the tolerance before $K$.
4. At fixed large bins approximate the extended $H_c$ times the square root product over the small coordinates by the angular construction on $[0,M]^S$. Clip inputs below one for the normalized extension and multiply the smoothed approximation to $H_c/\sqrt{A_S}$ by $A_S=\prod_{i\in S}s_i$. The weighted error estimate follows as before since $|\log x-\log y|\le2|\sqrt x-\sqrt y|$ for $x,y\ge1$. Degree $D\le C_{m,\epsilon}\sqrt K/q$ suffices. The sup norm of $P(Mz)$ on the unit cube is at most $C M^{|S|}$. Each product Chebyshev coefficient is at most $2^{|S|}$ times this bound and $\|T_j(2z-1)\|_{\rm coeff,1}\le7^j$ by recurrence. Summing over at most $(D+1)^{|S|}$ terms gives absolute coefficient sum at most $\exp(C_{m,\epsilon}\sqrt K/q)$, with $C_{m,\epsilon}$ independent of $K$.
5. The unbiased estimator of $(s/M)^r$ is $M^{-r}\sum_{u\in[W]^r} q^{-|\operatorname{range}u|}$. It includes repeated indices. The single falling factorial $(W)_r/(qM)^r$ would instead estimate $(s)_r/M^r$. The tuple estimator is at most $(W/(qM))^r$. Discard the entire score if any small validation count exceeds $T=BqM$ with fixed $B>2$. Conditional on inclusion of the $j$ distinct entries of a tuple, the count is $j+\operatorname{Bin}(s-j,q)$. For $s\le M$ and $j\le D\ll K/q$ this cutoff costs $\exp(-c K/q)$ times the uncensored nonnegative monomial expectation. Sum over coordinates, then absolute coefficients. Choose $K$ sufficiently large *after* the degree and bin constants. A bad pilot costs at most the capped envelope $\sqrt{A(s)}q^{-m/2}\exp(C\sqrt K/q)$ times its probability since $Z_i\le s_i$. Overflow is controlled by the same envelope times $\exp(-ck)$, enlarging the lower cutoff on $k/\sqrt n$ last. This also ensures $M\le n$.
6. Retain only the small index set $S$, the large rounded bins and small validation counts, with a zero-score cell for discards. For each cell $v$ let $b_v$ dominate the absolute score of every $c$. Split $S=\varnothing$ and $S\ne\varnothing$ before bounding $\sum_v b_v\mathbb E|\widehat p_v-p_v|$ by $\sqrt{(\sum_v b_v)(\sum_v p_v b_v)/N}$ on each part. The two sums of envelopes are at most $C n^{m/2}$ and $n^{p/2}\exp(C/q)$, respectively, by geometric summation and the cutoff. Their expectations are at most $C\mathbb E\sqrt A$ and $\exp(C/q)\mathbb E\sqrt A$. Drop restrictions on nonnegative envelopes and use Jensen on independent pilot counts conditional on $s$. Since $\mathbb E\sqrt A\gtrsim_m\sqrt n$, the sufficient sample order is at most $C(n^{p/2}+n^{(p-1)/2}\exp(C/q))$. Weighted arithmetic-geometric mean absorbs the second term into the stated sum after increasing the exponent constant.

## Part III

I found no further defect. Here $k$ is the order of marginal independence and training depth remains $m$. The two-set witness also works when the sets coincide. The field power sums guarantee injectivity for sums of $r$ distinct columns via the Vandermonde argument. Fixing extra items extends the bucket multiplicity bound to a subset of groups. The residual-set orthogonality argument is conditional on the seed and group signs. Its remaining minors can be bounded pointwise before applying character orthogonality. With one observed coin, each neighboring hidden bit changes the conditional mean by at most $2\delta\pi_s$ for the chosen terminal pair. Summing squared effects uses $\sum_s\pi_s^2\le3^m/Q$ and gives the stated information bound. The independent fallback is necessary near the cap when rounding the seed count upward overshoots the range.

## Significance and nearest precedents

The strongest claim is the fixed-report-law decision bound, including matching lower bounds under adaptive sampling, together with sharp estimation of its operational scale. The following comparisons narrow the defensible novelty claim.

* [Linial and Nisan, Approximate Inclusion-Exclusion](https://research.ibm.com/publications/approximate-inclusion-exclusion--1) already find a multiplicative transition at $\sqrt n$ for a union from intersection probabilities. [Sherstov, Theorem 14.18](https://web.cs.ucla.edu/~sherstov/pdf/Sherstov_Dissertation.pdf#page=318) gives the related additive duality for Boolean tests. The product of square roots, vanishing faces and activity restriction matter here.
* [Bogdanov and Williamson, Theorems 1 and 2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol080-icalp2017/LIPIcs.ICALP.2017.53/LIPIcs.ICALP.2017.53.pdf#page=2) already obtain the exponential dependence on $n/k$ for approximate local marginals and OR. [Bogdanov, Mande, Thaler and Williamson, Theorem 2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol145-approx-random2019/LIPIcs.APPROX-RANDOM.2019.71/LIPIcs.APPROX-RANDOM.2019.71.pdf#page=5) transfer symmetric exact matching at depth $r$ to polynomial times $\exp(-\Omega(r^2/k))$ marginal distance up to $k\le n/64$.
* The closest direct antecedent to the lower-bound transfer is [Williamson, Corollary 1.3 and Sections 4–5](https://arxiv.org/pdf/2605.13771#page=3). In the binary case it already supplies the hypergeometric attenuation used here. For the Part VI line put $d_0=n-m+2$ binary slots among uniformly inserted singleton labels. Observing $k\le d_0/2$ reports is postprocessing of at most $k$ binary draws. For $r<k$, substituting equal depth-$r$ marginals into that corollary gives $\sqrt{d_0+1}\exp(-(d_0-k)r^2/(6d_0 k))$. Thus even the multi-label lower-bound transfer on that line follows from the binary result. [Khare and Zhou, Theorem 4.5(2)](https://arxiv.org/pdf/0906.4242#page=18) give the multivariate down-up eigenvalues exactly.
* [Vinayak et al., Theorems 3.2–3.3](https://arxiv.org/pdf/1902.04553#page=6) use the related effective degree $\sqrt{k\log N}$ for binomial mixtures in a specified range under Wasserstein loss. [Musco et al., Definition 38 and Theorem 40](https://arxiv.org/pdf/2408.12385#page=37) use the product Jackson kernel for multivariate moment matching. The weighted approximation uniform over feasible decisions is the step to highlight here.
* [Wu and Yang, Eq. 21 and Remarks 1–2](https://arxiv.org/pdf/1407.0381#page=10) already use a pilot, low-probability polynomial estimation and a separate plug-in regime. [Their distinct elements analysis](https://arxiv.org/pdf/1612.03375#page=3) also has an $n/\log n$ threshold for a different single-urn problem. The geometric-bin envelope and capped independent thinnings address the present supremum and depth constraint.
* [Kong, Valiant and Brunskill](https://proceedings.mlr.press/v108/kong20b.html) compare estimating optimal value with finding a policy under a given reward law. The distinction between $V$ and $\Phi$ should be explicit wherever this literature is discussed.

I found no equivalent of the full combination in the primary sources checked. The targeted search cannot establish priority. A theoretical paper can justify the question as measuring what a report-only audit can miss. Application claims need evidence for fixed responses, exchangeability and a reason to require a hard cap per person. Even the largest attainable exchangeable gain shrinks as $O_m(n^{-p/2})$. The relative accuracy convention carries substantive weight.

## Independent finite checks

I used the root uv project at `4d58253`, lockfile blob `fc54caba6cff1bd7173dca05a7a06391e0fdcfae`, CPython 3.12.16 and NumPy 2.5.5. All inputs are deterministic synthetic populations. There is no fitted model, data split or random seed. The embedded program uses no manuscript routines.

* For $m=3,n=12$ I used three pairs in one group and two in the other, an exchangeable mixture with inactive histograms, and a nonlinear group-odd term. Enumeration of 531,441 report tables checked 38,610 conditional means before multiplying by the terminal orientation. Backward induction maximized one-record forward divergence and summed reverse divergence over adaptive reads. The largest mean error was below $2\cdot10^{-16}$ and the relative divergence discrepancy below $7\cdot10^{-14}$. The test uses small explicit tilts, so the general simultaneous bounded-function claim rests on its proof.
* Binary enumerations at $n=3,4,5,6$ gave respectively 3, 15, 219 and 7,839 balanced integer box circulations. These suffice for the convex objective because the fractional edges of any nonintegral feasible flow have no degree-one vertex, hence admit a cycle perturbation and cannot form a vertex. The cyclic rule maximizes each histogram tested. At $n=5$ the all-label $\Phi$ equals $1/5$ on **every active histogram**, while $\sqrt A$ varies. This is another reason to keep the analytic exact-depth claims separate.
* Small-support product mixtures matched all $k=m$-report histogram probabilities exactly in rational arithmetic for $m=2,3,4$. At $M=10^8$ and $n=2(m-1)M$ the respective analytic radius ratios were about 29.2, 229.8 and 575.6. The finite witnesses check the activity and moment constraints.
* Exact rational arithmetic checked 1,100 cutoff identities for the power estimators, including orders exceeding the count. A discrete angular smoothing check at $m=2,n=255,k=224$ used the cyclic rule, a 256-point grid per coordinate, and degrees 14, 30, 62, 126. The worst weighted approximation errors were 0.2754, 0.1665, 0.1171, 0.1154 rounded upward. The inverse residual was below $10^{-9}$ at every degree. These finite checks do not establish asymptotic convergence or numerical stability.

Run from the repository root. The program below and this text are one versioned unit.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
doc=agents/before-learning/matched/referee-radius.md
sed -n '/^~~~python$/,/^~~~$/p' "$doc" | sed '1d;$d' | taskset --cpu-list 0,1 uv run --locked --offline python -W error -
~~~

<details>
<summary>Check program</summary>

~~~python
"""Independent deterministic checks for the matched replacement review."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod, sqrt

import numpy as np


def check_transcripts():
    m, n = 3, 12
    d = comb(n, m)
    x = np.indices((m,) * n, dtype=np.int8).reshape(n, -1)
    s = np.stack([(x == a).sum(0) for a in range(m)])
    A = s.prod(0)
    weight = np.array([factorial(i) for i in range(n + 1)])[s].prod(0)
    weight *= (1 + 2*s[0] + 3*s[1]**2 + 5*s[2]**3) * (1 + 7*(A == 0))
    w = weight / weight.sum()
    scale = np.sqrt(n / A.clip(1)) * (A > 0)

    # Pairs 0,1,2 form one group and pairs 3,4 form the other.
    left = 2 * np.arange(5)
    d1, d2 = [(x[left] == a).astype(np.int8) - (x[left+1] == a) for a in (1, 2)]
    U = np.stack([
        d1[i]*d2[j] - d1[j]*d2[i] for i, j in product(range(3), range(3, 5))
    ])
    extra = U[0] * np.sign(x[2] - x[3]) * np.sign(x[4] - x[5])
    tau = 1/64
    theta = np.array([1, 1, -1, -1, 1, 1])
    tilts = np.vstack([tau*scale*U, tau*U, extra/9])
    assert (np.abs(tilts[:6]).sum(0) + np.abs(tilts[-1])).max() <= 1/4
    assert np.any(extra)
    K = np.where(A > 0, (s-1)/(n-m), 0)
    L = tau * np.stack([K @ (w*scale*A), K @ (w*A)]) / (m*d)
    q = np.bincount(9*x[0] + 3*x[1] + x[2], weights=w).reshape(m, m, m)
    row, col = np.indices((m, m))
    eps = np.sign(np.mod(col - row + 1, 3) - 1)
    costs = np.zeros((2, m, n, n, m, m))
    max_error, count = 0., 0

    for terminal in (10, 11):
        for i, j in combinations([i for i in range(n) if i != terminal], 2):
            key = 9*x[i] + 3*x[j] + x[terminal]
            cond = np.stack([
                np.bincount(key, weights=v*w) for v in tilts
            ]).reshape(13, m, m, m) / q
            pred = np.zeros_like(cond)
            if i < 6 and 6 <= j < 10:
                H = (i//2)*2 + (j-6)//2
                pred[[H, H+6]] = (-1)**(i+j) * eps[..., None]*L[:, None, None, :] / (2*q)
            max_error = max(max_error, float(np.abs(cond - pred).max()))
            count += q.size*len(cond)
            # Both divergences are even in the terminal orientation.
            u = (theta @ cond[:6].reshape(6, -1)).reshape(q.shape) + cond[-1]
            v = cond[6:12]
            forward = (0.5+u)*np.log1p(2*u) + (0.5-u)*np.log1p(-2*u)
            reverse = -0.5*np.log1p(-4*v*v).sum(0)
            val = np.stack([q*forward, q*reverse]).transpose(0, 3, 1, 2)
            costs[:, :, i, j] = np.maximum(costs[:, :, i, j], val)
            costs[:, :, j, i] = np.maximum(costs[:, :, j, i], val.swapaxes(2, 3))
    assert max_error < 1e-11
    # Maximize over adaptive choices in reverse order.
    best = costs.sum(5).max(3).sum(3).max(2)
    P = 2 * q[[1, 2, 0], [2, 0, 1]].T
    a, b = L[:, :, None] / P
    closed = np.stack([
        (P*((0.5+a)*np.log1p(2*a) + (0.5-a)*np.log1p(-2*a))).sum(1),
        (-0.5*P*np.log1p(-4*b*b)).sum(1),
    ])
    np.testing.assert_allclose(best, closed, rtol=1e-8, atol=0)
    print("paths", len(w), count, max_error, np.max(np.abs(best/closed - 1)))
    print("optimal forward and summed reverse KL", best)


def check_sharp_oracle(n):
    # Integer circulations with |edge| <= 1. The last vertex closes row sums.
    d = comb(n, 2)
    edges = list(combinations(range(n-1), 2))
    r = np.zeros((3**len(edges), n, n), dtype=np.int8)
    z = np.indices((3,)*len(edges), dtype=np.int8).reshape(len(edges), -1) - 1
    for (i, j), v in zip(edges, z, strict=True):
        r[:, i, j], r[:, j, i] = v, -v
    r[:, :-1, -1] = -r[:, :-1].sum(2)
    r[:, -1, :-1] = -r[:, :-1, -1]
    r = r[np.max(np.abs(r), axis=(1, 2)) <= 1]
    assert not r.sum(2).any()
    masks = np.array(list(product((0, 1), repeat=n)), dtype=np.int8)
    gap = np.abs(r @ masks.T)
    vals = np.stack([gap.sum(1), (gap*masks.T).sum(1)], axis=1)
    cyc = (np.arange(n)[:, None] - np.arange(n)) % n
    cyc = ((cyc > 0) & (2*cyc < n)).astype(np.int8) - (2*cyc > n)
    ix = np.flatnonzero((r == cyc).all(axis=(1, 2)))[0]
    best = []
    for s in range(n+1):
        score = vals[:, :, masks.sum(1) == s].sum(2)
        assert (score[ix] == score.max(0)).all()
        best.append(tuple(Fraction(int(a), 2*d*comb(n, s)) for a in score[ix]))
    print("circulations", n, len(r), [(str(a), str(b)) for a, b in best])


def check_active_ratios(m, M):
    # Barycentric weights on m+2 nodes annihilate every power through m.
    k = m
    u = [1, int(sqrt(M))] + [M*i//k for i in range(1, k+1)]
    v = [Fraction(1, prod(x-y for y in u if y != x)) for x in u]
    c = sum(a for a in v if a > 0)
    sides = [
        [(x, sign*a/c) for x, a in zip(u, v) if sign*a > 0] for sign in (-1, 1)
    ]
    n = 2*(m-1)*M
    out = []
    for side in sides:
        laws = []
        for sample in product(side, repeat=m-1):
            a = [i for i, _ in sample]
            laws.append(((*a, n-sum(a)), prod(b for _, b in sample)))
        assert sum(w for _, w in laws) == 1
        moments = []
        for cuts in combinations(range(1, k+m), m-1):
            h = [j-i-1 for i, j in zip((0, *cuts), (*cuts, k+m))]
            moments.append(sum(
                w*prod(comb(a, b) for a, b in zip(s, h)) for s, w in laws
            ))
        out.append((moments, sum(float(w)*sqrt(prod(s)) for s, w in laws)))
    assert out[0][0] == out[1][0]
    ratio = max(o[1] for o in out) / min(o[1] for o in out)
    print("active", m, n, k, len(out[0][0]), ratio)


def check_powers():
    checks = 0
    for q in (Fraction(1, 4), Fraction(1, 16)):
        for s in range(10):
            mass = [comb(s, x)*q**x*(1-q)**(s-x) for x in range(s+1)]
            stirling = [1] + [0]*s
            for r in range(10):
                score = [
                    sum(comb(x, j)*factorial(j)*stirling[j]/q**j for j in range(x+1))
                    for x in range(s+1)
                ]
                assert sum(a*b for a, b in zip(mass, score)) == s**r
                assert all(y <= (x/q)**r for x, y in enumerate(score))
                for t in range(s+1):
                    left = sum(mass[x]*score[x] for x in range(t+1, s+1))
                    right = 0
                    for j in range(s+1):
                        b = sum(
                            comb(s-j, x)*q**x*(1-q)**(s-j-x)
                            for x in range(max(t-j+1, 0), s-j+1)
                        )
                        right += b*comb(s, j)*factorial(j)*stirling[j]
                    assert left == right
                    checks += 1
                stirling = [0] + [stirling[j-1] + j*stirling[j] for j in range(1, s+1)]
    print("power tails", checks)


def check_jackson(n=255, k=224, grid=256):
    # Each row of the binary cyclic rule has one zero and equally many +/- entries.
    h = (n-1)//2
    s = np.arange(n+1)
    A = s*(n-s)
    f = np.array([
        sqrt(n)/2 * sum(
            abs(2*i+z-j)*comb(h, i)*comb(h, j-i-z)
            for z in (0, 1) for i in range(min(h, j-z)+1)
        ) / comb(n, j)
        for j in range(n+1)
    ])
    a = np.arange(grid)
    u = 2*np.pi*np.minimum(a, grid-a)/grid
    x = np.sqrt(n)*np.sin(u/2)
    dist = np.full((grid, grid), np.inf)
    g = np.zeros_like(dist)
    for j in range(1, n):
        delta = np.maximum(abs(x[:, None]-sqrt(j)), abs(x[None, :]-sqrt(n-j)))
        g[delta < dist] = f[j]/A[j]
        dist = np.minimum(dist, delta)
    phi = 2*np.pi*a/grid
    theta = 2*np.arcsin(np.sqrt(s/n))
    phase = (theta[:, None]-phi[None, :])/(2*np.pi)
    H = np.array([
        [comb(j, i)*comb(n-j, k-i)/comb(n, k) for i in range(k+1)]
        for j in range(n+1)
    ])
    U, sing, V = np.linalg.svd(H, full_matrices=False)
    for ell in (4, 8, 16, 32):
        b = (ell*np.sinc(ell*phase)/np.sinc(phase))**4
        norm = b.sum(1)
        assert norm.max()/norm.min() < 1 + 1e-12
        b /= norm[:, None]
        y = A*((b @ g)*b[::-1]).sum(1)
        deg = 4*(ell-1)+2
        beta = prod((k-i)*(n+2+i)/((n-i)*(k+2+i)) for i in range(deg))
        np.testing.assert_allclose(sing[deg]**2*(k+1)/(n+1), beta, rtol=1e-9, atol=0)
        z = V[:deg+1].T @ ((U[:, :deg+1].T @ y)/sing[:deg+1])
        err = float(abs(H @ z - y).max())
        assert err < 1e-9
        rel = max(abs((y-f)[1:-1])/np.sqrt(A[1:-1]))
        print("Jackson", deg, rel, err)


if __name__ == "__main__":
    check_transcripts()
    for n in range(3, 7):
        check_sharp_oracle(n)
    for m in (2, 3, 4):
        for M in (10000, 100000000):
            check_active_ratios(m, M)
    check_powers()
    check_jackson()
~~~

</details>
