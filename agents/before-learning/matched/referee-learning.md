# Referee report on learning a matched decision

**Version reviewed** — `a82f5e0db544704a1a2b866cd55f6b51b509a3ac`. The line numbers below refer to that snapshot of [paper.tex](paper.tex), [onset.tex](onset.tex), [marginal.tex](marginal.tex) and [learning.tex](learning.tex). The extensions after the report are my own proposals and play no part in this verdict.

## Recommendation

**Borderline reject at a leading ML theory venue in this form.** I found no counterexample to the stated minimax orders under the stated experiment. The most substantial contribution is the lower bound for uniform replacement under adaptive sampling. It constructs one population law over complete tables, makes many hidden coefficients simultaneously useful to a feasible replacement, and limits the information obtained even when the learner picks each next query adaptively. A second valuable result is the derivation of a sampling cap from exact matching, which explains why adaptation across people loses its advantage for discovery.

The current abstract omits all the statistical results. Readers get a geometric result and then a list of rates, with little explanation of which parts a generic learning theorist could already predict. More seriously, the paper leaves open when the benchmark itself is large. A small **absolute** regret can mean that any replacement does nearly as well as the oracle. I would reconsider a revision that identifies a property of the population governing this distinction, proves a sharp corresponding statement and explicitly confronts the antecedents below. The proposed extension is one way to do so.

## What survives an adversarial check

1. **Information order is doing work.** With only support-wise matching on $x=(0,0,1)$, the deterministic lists $13$ and $23$ give identical reports with different first items. Conversely, allow access to all of $x$ in advance. For each binary table on three items choose the first two equal-report items in a fixed ordering, let the policies start on opposite members, and query the same third item. The report words agree on every table and the first items differ. These are counterexamples to two weakenings of [onset.tex, lines 4–48](onset.tex). They isolate the assumptions behind the theorem. The construction is about the order in which fixed answers can be read. It supplies no causal identification argument for an item that changes a later answer.

2. **The projection is exact.** Recoloring the terminal item cannot affect a path counted in the unused-report lemma. Each such path avoids the item before the terminal query. On a distinct-symbol prefix the two-list test forces the last-coordinate swaps, which generate all permutations. The forced rows have total variation at most one on ordered tuples, hence $\ell_1$ mass at most $2/m!$ on increasing tuples. There are exactly $m!$ usable rows. The inverse construction has consistent shorter prefixes because its last-coordinate sums vanish. This also explains why the uniform baseline's capacity is $1/d$ and why the free-pair bound in [marginal.tex, lines 14–95](marginal.tex) cannot be used as an attainable replacement guarantee. I checked the sign on the elementary replacement by moving the appended element back $m-i$ positions after deletion $i$.

3. **The dense family is the difficult step.** In [learning.tex, lines 237–309](learning.tex), $L^1$–$L^2$ interpolation of the decoupled sign polynomial bounds the support function of the image of the entire bounded-function ball. Finite-dimensional separation therefore gives simultaneous moments for each $j$. Projection onto the component odd in each group preserves every required character. Conditioning on one sign per group then leaves only that product. This last projection matters. A bound on the moments alone would allow lower-order information to leak. At the reference, repeated $A_k$ rows are collinear even when dependent. For distinct groups the averaged last column equals the sum of the other columns minus $1/2$, so the entire reference disappears in a cycle contraction. Opposite orientations give a cycle even when two blocks have different hidden signs.

4. **Adaptivity is covered under a precise transcript convention.** Include all chosen identities and responses in the history, and generate randomness independently of the people. For fixed algorithm randomness, the event of following a particular within-person path restricts only the responses it reads. An informative path therefore ends with a coin whose bias depends on a single hidden sign. For the dense prior this gives $I(\theta;D)\le4N\delta^2$, and independence yields $\sum_i I(\theta_i;D)\le I(\theta;D)$. With $L\asymp_m nr$, choosing $r\asymp_m \max\{1,\min(\sqrt{N/n},n^{m-1})\}$ yields the claimed crossovers at $N\asymp n$ and $N\asymp_m d^2/n$. The disclosed law of $X$ is common for each such family. It can vary with the problem size and budget. The argument for the rates at depth $m$ uses one terminal outcome. Several outcomes from paired items could reveal joint moments of the $f_j$.

5. **The discovery logarithm is real.** In [learning.tex, lines 168–226](learning.tex) the centered sparse tilt vanishes after any missing input is integrated out. In the unrestricted case sum the reverse divergences under the common reference. Under conditional matching use the forward divergences instead. A nonzero tilt requires a distinct prefix, and only there does the $2/(n)_m$ cap follow from alternation. Summing over the at most $(m-1)!$ orders with the designated item last gives at most $2/(md)$ for any given target. The list argument only requires a feasible cycle with target coefficient $2/(m+1)$. It does not require identifying the optimal cycle uniquely. For randomized precommitted designs, condition on the common seed and average the forward divergences. For the matched case, apply the cap to the randomized policy conditional on the observed past. Conditioning additionally on its internal randomness could destroy matching. The loss sign, $4m!$ scaling and one-coordinate stability bound in lines 129–164 check out.

6. **A stronger statement about depth is available.** Given distinct projected decisions $c,c'$, pick $F$ with $(c-c')_F\ne0$. Use positive and negative versions of the sparse tilt. Their joint laws on any $m-1$ complete item records agree, even if the designated terminal item is in that subset. A missing probe integrates out the tilt and the other observed outcomes have the same conditional law. Yet the value difference is $\pm a_m\delta(c-c')_F$. For each nonzero projected contrast this gives two possible populations with identical observable laws and opposite values. Keep the shared-sign construction in lines 340–353 for a lower bound independent of $n$ for replacement. One coordinate alone can be worth only $O(1/d)$ there.

## Prior work and the remaining contribution

- **Completion.** Expanding the determinant embeds the population array into a fixed-$m$ multiple of the convex hull of rank-one sign tensors, restricted to increasing tuples. Each bounded rank-one factor can be randomized to a sign factor with the same mean. The finite-product least-squares argument is short and correct. The normalized squared-error scale $\sqrt{n/N}$ and its square root in value have close precedents. [Cai and Zhou, Theorems 3.1 and 3.3](https://arxiv.org/pdf/1303.0341#page=9) [Ghadermarzy, Plan and Yılmaz, Theorems 8 and 16](https://arxiv.org/pdf/1711.04965#page=15) [Binary measurements, Theorems 3 and 11](https://arxiv.org/pdf/1804.00108#page=10)
- **Check the actual packing.** The cited tensor proof stacks one matrix across the remaining modes. Its packing lemma assumes $r/\gamma^2\le N_{\rm side}$, so the displayed construction supplies at most a quadratic scale in the side length for the stated log-cardinality guarantee. The binary paper uses the same restriction. Neither packing establishes a joint report/outcome law, control for adaptively chosen within-person probes, or decision cost in the quotient by $\operatorname{im}\partial^\top$. The manuscript's $b\ell^{m-1}$ independent signs reach order $d$ even for $m>2$. This is a useful, specific comparison. [Continuous measurements, Lemma 28 and proof](https://arxiv.org/pdf/1711.04965#page=39) [Binary measurements, Lemma 19](https://arxiv.org/pdf/1804.00108#page=21)
- **The analytic ingredient is classical.** Multiple Khintchine already gives $\mathbb{E}|U|\ge2^{-p/2}\|u\|_2$, stronger than the self-contained $3^{-p/2}$ used here. Credit the inequality and emphasize the joint-law and orientation construction. [Núñez-Alarcón and Serrano-Rodríguez, Theorems 3.1 and 3.4](https://arxiv.org/pdf/1704.01029#page=10)
- **Discovery.** The half-power mirror calculation follows familiar nonnegative importance-weighted loss analysis. Fixed-confidence identification of constrained mixtures and restrictions on how arms can be sampled have already been studied. The protocol-specific work here is deriving the lifted feasible set, finding the sparse table law and proving the exposure cap on precisely the histories carrying information. [Audibert, Bubeck and Lugosi, Theorem 3.2](https://www.microsoft.com/en-us/research/wp-content/uploads/2017/01/MOR_ABL.pdf#page=8) [Carlsson et al., §§2–3](https://proceedings.mlr.press/v238/carlsson24a/carlsson24a.pdf#page=2) [Poiani, Metelli and Restelli, Theorem 1 and Proposition 2](https://arxiv.org/pdf/2308.15552#page=4)
- **Adaptation.** A balanced batch of $K$ ordinary arms already incurs the $\sqrt{K\log K/N}$ lower-bound scale. The corresponding logarithmic advantage in adaptive canonical-basis identification is familiar. Here the training rule can adapt across people and still pay that logarithm because matching restricts the informative histories. [Xiao et al., Theorem 1](https://proceedings.mlr.press/v139/xiao21b/xiao21b.pdf#page=3) [Maiti, Xu and Jamieson, introduction](https://arxiv.org/pdf/2605.15663#page=1)
- **Partial monitoring.** Estimability by functions on observed coordinates and observability of payoff differences via signal spans predate this paper. A depth-$k$ adaptive decision tree also produces a sum of functions of at most $k$ entries, by summing its leaf contributions. The contribution here is pinning the obstruction to the exact matched-policy projection and exhibiting dimension-independent regret for two different comparators under an i.i.d. law. Cumulative online regret classifications do not by themselves give this fixed-budget risk table. [Chaudhuri and Tewari, Lemma 14](https://arxiv.org/pdf/1608.06408#page=18) [Kirschner, Lattimore and Krause, Eq. 14](https://arxiv.org/pdf/2302.03683#page=13)

I found no equivalence of the full theorem in the primary sources checked. This is a targeted search and a judgment of incremental contribution. It cannot establish priority.

## Revision priorities

1. Lead with the question of which useful differences survive an audit and how many people are required to learn one. Put the minimax comparison in the abstract. Specify the conditional, all-table nature of matching and the single terminal measurement immediately. Separate the cost of optimizing a free pair from the attainable gain of a specified replacement.
2. Include the population restriction below or another result ruling out vacuous benchmarks. Explain why an exchangeable report law can make replacement easy in absolute units while discovery remains hard. Give the two counterexamples above to reading the quantifiers loosely.
3. Use the centered statistic below. Separate the inherited generic arguments from the two embeddings into actual table laws. Avoid a claim of statistical efficiency for growing $m$ or a tractable general tensor algorithm.
4. Clarify the nearest transfer to realistic baselines. If for every distinct-symbol $h$ and ordered list $i$ a known baseline satisfies $a/(n)_m\le p^0_h(i)\le b/(n)_m$ with fixed $0<a\le1\le b$, its decision set lies between $a\mathcal C_U$ and $b\mathcal C_U$. The rates transfer up to these constants. Under baseline collection multiply the centered statistic by $1/[(n)_m p^0_h(i)]$ on usable paths and return zero elsewhere. The discovery cap becomes $2b/(n)_m$. For the dense prior the oracle is worth at least $a$ times the uniform optimum. The expected learned value is at most $b$ times that optimum times $\sqrt{8N\delta^2/L}$ by the same posterior argument. Choose the constant in $\delta$ accordingly. Deterministic sorted lists can violate this coverage completely.

---

# Extension note on the law of reports

This section gives new arguments for a possible revision. All claims use the original information protocol, $p=m-1$, $d=\binom{n}{m}$ and fixed $m\ge2$. The numerical checks at the end are separate from the proofs.

## A population bound and an estimator

For increasing $p$-sets $S$ define
$$
 \psi_S(X)=\det[\mathbf{1}\{X_i=t\}-1/m]_{i\in S,\,t=1,\ldots,p}.
$$
For an array indexed by $k$-sets use boundary $\partial_k$ with deletion sign $(-1)^{k-i}$ at position $i$. In particular, $\partial_1$ is summation. Define
$$
 G=\mathbb{E}[\psi\psi^\top],\qquad
 \lambda=\sup_{\partial_p v=0,\ \|v\|_2=1}\mathbb{E}\langle v,\psi\rangle^2,
 \qquad \alpha=p!/m^m .
$$
These are second moments. Subtracting the mean of $\psi$ could erase useful signal.

For any $m$-cycle $c$ and each $j$ let $c_j(S)=c(S,j)$, using alternation and zero on repeats. Then $\partial_p c_j=0$ by swapping $j$ past the summed coordinate. Every $m$-set contributes to $m$ slices, so $\sum_j\|c_j\|_2^2=m\|c\|_2^2$. In the determinant defining $w$, center the report columns at $1/m$ and the outcome column at $1/2$, and call the resulting population array $\widetilde w$. All new terms containing a constant column disappear against a cycle. Expansion in the final column and Cauchy–Schwarz twice give
$$
 |\langle c,w\rangle|
 =\left|\sum_j \mathbb{E}[(Y_j-1/2)\langle c_j,\psi\rangle]\right|
 \le \tfrac{1}{2}\sqrt{mn\lambda}\,\|c\|_2 .
$$
In particular the **uniform replacement oracle is worth at most $\tfrac{1}{2}\sqrt{mn\lambda/d}$**. Every feasible output enjoys this absolute bound, so its regret is at most twice the bound without needing to know $\lambda$.

The centered minor on an ordered prefix is $\epsilon_h/m$. Repeats give zero. For the canonical $1,\ldots,p$ it is $\det(I-\mathbf{1}\mathbf{1}^\top/m)=1/m$, and the $m$ possible rows sum to zero, giving all other signs. Order a chosen set uniformly and use
$$
 \widetilde V=\sigma\,\epsilon_h (Y_{I_m}-1/2).
$$
Given a terminal identity, reordering the preceding items multiplies both signs by the same parity. Averaging over the $m$ terminal identities gives the expansion of the centered determinant. Hence $\mathbb{E}[\widetilde V\mid F]=\widetilde w_F$ and $|\widetilde V|\le1/2$. This removes the factorial from the upper-bound estimators. Use the centered hull in least squares and loss $(1-2e\widetilde V)/2$ for discovery. Its mean is $1/2-\langle c,\widetilde w\rangle/2$ under the original lift. A deterministic outcome column remains affine in $Y$, and the centered hull still has at most $(2m)^n$ candidate vertices. For the binary semidefinite relaxation the centered columns have entries $\pm1/2$ on deterministic binary tables.

## An exact exchangeability calculation

Write $D=\partial_m$, $P$ for orthogonal projection onto $\ker\partial_p$, and $h=D^\top\psi$. Then $h_F$ is the determinant with columns for reports $1,\ldots,p$ and a final column of ones. Thus $h_F^2$ indicates that all symbols occur on $F$. The complete-simplex identity
$$
 DD^\top+\partial_p^\top\partial_p=nI
$$
follows by counting $n-p$ upper and $p$ lower diagonal contributions. Off-diagonal contributions from a single replacement cancel in pairs. Since $\partial_pD=0$, it follows that $DD^\top=nP$. This is the standard complete-skeleton Laplacian calculation. [Parzanchevski, Rosenthal and Tessler, Proposition 3.1](https://www.ias.edu/sites/default/files/math/csdm/14-15/ParRosTes.pdf#page=13)

Consequently
$$
 \lambda=\|PGP\|_{\rm op}
 =n^{-1}\|\mathbb{E}[h h^\top]\|_{\rm op}
 \le n^{-1}\mathbb{E}\!\prod_{a=0}^{m-1}|C_a|
 \le n^p/m^m .
$$
The second equality uses the isometry $D^\top/\sqrt n$ on the cycle space. The first upper bound is the trace bound.

Suppose the report law is exchangeable under permutations of the **items**, with no restriction on $Y$ other than the original range. Then $G$ has common diagonal $u$. If two $p$-sets differ in at least two elements on each side, swapping two elements belonging exclusively to the first changes the sign of just one determinant, forcing that entry to zero. For sets with $p-1$ common elements, orient the common elements first in the same order. The expectation has a common value $v$ in those orientations. Returning to increasing order gives exactly the off-diagonal signs of $\partial_p^\top\partial_p$. Thus
$$
 G=(u-pv)I+v\partial_p^\top\partial_p,\qquad
 \lambda=\Pr(X\text{ has all symbols on a fixed }m\text{-set})/m .
$$
For the second identity evaluate the quadratic form at $D e_F$, whose squared norm is $m$. In particular $\lambda\le1/m$. Under i.i.d. uniform reports, $G=\alpha I$ because an unshared centered row gives zero off-diagonal expectation and a distinct prefix has squared minor $1/m^2$.

The absolute oracle improvement for an exchangeable report law is $O_m(n^{-(m-1)/2})$. Item-independent reports with item-specific marginals need not have this property. Even a single deterministic balanced table has independent coordinates and attains $\lambda=n^p/m^m$ when $m$ divides $n$.

## Sharp minimax classes

Let $1\le R\le n^p$ and restrict only the report marginal by $\lambda\le\alpha R$. For sufficiently large $n$ the replacement risks for unrestricted, matched-uniform and precommitted training all obey
$$
 \mathfrak R_U(N,R)\asymp_m
 1\wedge\sqrt{nR/d}\wedge(n/N)^{1/4}\wedge\sqrt{d/N}.
$$
Discovery retains both original rates, since its sparse lower bound already has i.i.d. uniform reports. The largest $R$ covers every law by the trace calculation. The replacement upper bound follows from the oracle bound and the original estimators. The same learning rule can attain all the displayed upper bounds, as the choice between the two estimators uses only $m,n,N$.

**Lower construction.** Retain the block counts, opposite orientations, $r=\ell^p$, $L=br$, hidden signs and functions $f_j$ from [learning.tex, lines 237–278 at the reviewed revision](learning.tex). Specifically, $\ell\le\lfloor n/(4p)\rfloor$, $a=\lfloor n/(4p\ell)\rfloor$, $b=\lfloor n/4\rfloor$, and each $A_k$ has $\ell$ pairs of orientations with $a$ copies per orientation. In $B$ put $b$ oriented pairs and any remaining singletons. Change how reports are made.

- Draw an independent uniform report for each triple $(k,h,\xi)$ and copy it $a$ times. Give each item in $B$ its own independent uniform report.
- Define $S_{kh}$ as the sign of $\mathbf{1}\{X_{kh,+}=k\}-\mathbf{1}\{X_{kh,-}=k\}$ with independent fair tie-breaking. The $S_{kh}$ are independent and fair. Direct conditioning gives
  $$
  \mathbb{E}[S_{kh}\mid X_{kh,\xi}=t]=\xi(\mathbf{1}\{t=k\}-1/m).
  $$
- Outcomes vanish off report 1. On report 1 use conditionally independent fair coins except that a paired $B$ item $(j,\xi_B)$ uses mean $1/2+\xi_B f_j(S)$. Every single-item law is identical, including the conditional outcome mean given its own report. All parameters share the same full report law.

A $p$-set repeating a base variable has determinant zero. All others fall into blocks indexed by their unordered sets of base variables. Within a block the determinants agree up to sign. Different blocks are orthogonal by a missing centered row. Each block has at most $a^p$ entries with diagonal $\alpha$, hence $\lambda\le\|G\|_{\rm op}\le\alpha a^p$.

The reference $f_j=0$ has $w^0=0$ entrywise because its conditional outcome means are half the first indicator column. Missing a whole probe group integrates out a bias by oddness. A changed set therefore contains exactly one item of each $A_k$ and one paired $B$ item. In a probe row,
$$
 \mathbb{E}[S_{kh}\mathbf{1}\{X_{kh,\xi}=t\}]
  =\xi(\mathbf{1}\{t=k\}-1/m)/m .
$$
After factoring out the row orientations, the matrix is $(I-\mathbf{1}\mathbf{1}^\top/m)/m$ with determinant $m^{-m}$. The terminal report equals 1 with probability $1/m$. Independence across probe groups and the moment condition on $f_j$ now give
$$
 w_F=m^{-(m+1)}\delta\theta_{j,H}\xi_B\prod_k\xi_k .
$$
The sign pattern, zero elsewhere, is a cycle by opposite-orientation cancellation. Its $1/d$ scaling attains the uniform optimum. Each sign controls $2(2a)^p$ sets as before.

On an informative adaptive trajectory, only one report per probe group has been observed. Given this path the corresponding latent signs are conditionally independent across groups. The other latent signs remain independent of the observed probe reports and the selected signs. Thus averaging the moment identity over the selected signs conditional on their reports yields a terminal bias of magnitude at most $\delta$, with the factor $\prod_k \xi_k(\mathbf{1}\{X_{I(k)}=k\}-1/m)$ where $I(k)$ denotes the queried member of $A_k$. A path missing a group has zero bias. The same $4N\delta^2$ information bound and rounding argument apply.

Choose $\ell$ by rounding and clipping to the allowed range so $a\le R^{1/p}$ and
$$
 r=\ell^p\asymp_m
 \max\{n^p/R,\min(\sqrt{N/n},n^p)\}.
$$
For example take the ceiling of the $p$th root on the right and truncate at $\lfloor n/(4p)\rfloor$. At truncation $a=1$ for large $n$. With $\delta=c_m\min(r^{-1/2},\sqrt{nr/N})$ and small $c_m$, a constant fraction of signs remain wrong. This yields the asserted minimum. Each law can be mixed with half the common i.i.d. reference independently per person for full support on every admissible binary table. That halves the gains, respects the spectral cap by convexity and cannot increase the per-person divergence bound by joint convexity.

At $R=1$ the construction has $a=1$ and i.i.d. uniform reports. Thus even for this one known report law the replacement risk is $\asymp_m \sqrt{n/d}\wedge\sqrt{d/N}$. The same order follows for the class of all exchangeable report laws. In the i.i.d. case the original $N$ of order $n$ for a sufficiently small **fixed** absolute target eventually ceases to be necessary, since the oracle itself falls below that target.

**At most $m-1$ probes.** Even allowing both readings at every probe, the minimax replacement risk in this class stays of order $1\wedge\sqrt{nR/d}$ for every sample size. The oracle bound proves the upper bound. For the lower bound take $r\asymp_m n^p/R$ as above, $\delta=c_m/\sqrt r$ and a common function $f$ for every terminal pair, using all positive moment signs. In two worlds draw a single bit $H\in\{-1,1\}$ per person with $\Pr(H=1\mid S)=1/2\pm f(S)$. Let paired outcomes be $\mathbf{1}\{X_i=1\}(1+\xi_i H)/2$ and leave every other entry unchanged. A subset containing a paired terminal item misses a whole probe group. Oddness in that group makes the posterior of $H$ fair given those reports. All observed unpaired and probe outcome coins supply independent noise conditional on their reports. The two worlds have the same law on every $m-1$ complete entries. Their objectives are opposite on every common decision and both oracles attain the desired scale. Discovery retains its dimension-independent obstruction by the sparse two-world argument with i.i.d. uniform reports.

## Two limitations of the spectral parameter

**The class bound can overstate the value for a particular law.** Suppose $m\mid n$. With probability $\rho=p!/n^p$ use a fixed balanced labeling with a fresh uniform permutation of its symbols. Otherwise give every item the same uniformly random symbol. Each item is marginally uniform. On active draws $hh^\top$ is fixed with trace $(n/m)^m$, so $\lambda=\alpha$, exactly as under independent uniform reports. All matched gaps are at most $\rho$ because the inactive draws are frozen. This is much smaller than the worst attainable replacement gain of order $n^{-p/2}$ under the independent law. Mixing an additional $o(\rho)$ fraction of the independent law gives full support and keeps $\lambda=\alpha$.

**Its value can itself be hidden.** For unrestricted laws, identifying $\lambda$ from coordinate marginals requires depth $2p$ in the worst case once $n\ge2p+1$. Sufficiency follows entrywise from $G$. For necessity take $q=\lfloor(n-1)/p\rfloor$ disjoint $p$-blocks $B$ and an unused largest item $j$. Draw a fair hidden sign $H$. Conditional on it, draw blocks independently with density $1+H\psi_B$ relative to the uniform product law, and all remaining items independently uniform. This density is positive and normalized. Set all outcomes to zero in both worlds. Every proper block marginal is uniform after integrating out a centered row. Any set of fewer than $2p$ items contains at most one whole block, whose tilt vanishes on averaging $H$. Thus even adaptive transcripts of that depth have exactly the independent-world law.

Let $v=\sum_B D e_{B\cup\{j\}}$. For $p\ge2$, the boundaries have disjoint supports and $\|v\|_2^2=qm$. Conditional on $H,X_j$, each $h_{B\cup\{j\}}$ has mean $H\alpha$ by expanding along the last column. Its marginal second moment is $m\alpha$. Hence
$$
 \lambda\ \ge\ \mathbb{E}\langle v,\psi\rangle^2/(qm)
 =\alpha+(q-1)\alpha^2/m .
$$
The lower bound grows linearly in $n$ for fixed $m\ge3$, whereas independence gives $\alpha$. For $p=1$ the all-equal fair binary and i.i.d. fair binary laws have identical singleton marginals but different projected second moments. Thus for $m\ge3$, $m$ probes can suffice to learn the decision even though they cannot identify the spectral parameter controlling the worst-case class.

## Optional scale check for the uniform baseline

For a uniform replacement $c$ and one table with all labels represented put $A=\prod_a |C_a|$. Draw one representative $J_a$ uniformly and independently from each class. Orient the transversal in order $(1,\ldots,p,0)$ and write $c(J)$ in that orientation. Omitting each outcome coordinate's own symbol in turn gives
$$
 \langle c,w(x,y)\rangle
 =A\,\mathbb{E}\!\left[c(J)\sum_a(y_{J_a}-\bar y_a)\right]
 \le \frac{A}{d}\,\frac{\sqrt m}{2}.
$$
Here $\bar y_a$ is the class mean. The transversal coefficients sum to zero by within-class balance, and independence bounds the variance of the sum by $m/4$. This scale can be much smaller than the free-pair width.

For equal even class sizes $s$, let half the outcomes in each class be one and half zero. The exact uniform-replacement optimum is
$$
 \frac{A}{2d}\,\mathbb{E}\left|\sum_{a=1}^m R_a\right|
$$
for independent fair signs $R_a$. The upper bound follows directly from the expectation above, using the absolute value inside. Here is a feasible extension attaining it. Let $t(J)$ be the sign of the centered sum with ties zero. Decompose $t=\sum_a t_a$ into martingale differences as the representatives are revealed in a fixed order. For each fixed choice of the other representatives, $t_a$ has mean zero over $J_a$. Use the elementary replacement boundaries from [marginal.tex, lines 45–58](marginal.tex). For each unordered pair of old and new representatives of class $a$, fix one orientation for all choices of the other classes and give the boundary weight
$$
 [t_a(\mathrm{new})-t_a(\mathrm{old})]/s.
$$
The resulting transversal coefficients are $t$. A repeated set duplicates a class $a$ and omits a class $b$. Its signed coefficient is, up to one common orientation sign, the average of the displayed numerator over all $s$ choices in $b$. If the two $a$-items have the same outcome, it vanishes. Otherwise the prior conditional mean in the martingale difference cancels and the average over the missing balanced sign equals an average of $[\operatorname{sgn}(z+2)-\operatorname{sgn}(z-2)]/2$ up to sign, bounded by one. No further sets occur. Dividing the cycle by $d$ proves feasibility. For $m\mid n$ and large balanced classes, $A/d$ approaches $m!/m^m$ at fixed $m$.

## Independent numerical checks

The code below uses no manuscript routines, fitted data or holdout. I ran it in the root uv environment with CPython 3.12.16 and NumPy 2.5.5, lockfile blob `fc54caba6cff1bd7173dca05a7a06391e0fdcfae` shared with the reviewed revision. The examples are deterministic finite populations. Float comparisons use absolute tolerance $10^{-10}$ and zero relative tolerance.

- For $m=2,3,4$, all 4,355 label vectors on $n=m+2$ items and all 110 histogram classes gave the predicted projected matrix and exchangeability scalar.
- The repeated-copy examples with two copies per orientation and $(m,\ell)=(2,3),(3,2),(4,1)$ checked 10,721 underlying probe assignments and 12,256 feasible conditional cells. They test a chosen odd function, the raw Gram norm, the conditional tilts, the uncentered determinant coefficient after integrating one terminal report, and cycle closure. They do not numerically certify the general bounded-function existence argument.
- Averaging the centered statistic over every order agreed with the determinant for every report assignment and binary outcome vector on one $m$-set, $m=2,\ldots,5$.
- The two-block hidden law gave identical lower-order marginal counts on all 31 maximal proper-depth subsets tested at $m=3,4$, and the predicted strictly larger Rayleigh quotient.
- For two representatives per class and $m=2,\ldots,8$, the elementary boundaries gave the prescribed transversal signs, zero boundary and no coefficient exceeding one before scaling.

Reproduce from the repository root with this file present.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
doc=agents/before-learning/matched/referee-learning.md
sed -n '/^~~~python$/,/^~~~$/p' "$doc" | sed '1d;$d' | taskset --cpu-list 0,1 uv run --locked --offline python -W error -
~~~

<details>
<summary>Independent check program</summary>

~~~python
from collections import defaultdict
from itertools import combinations, permutations, product
from math import comb, factorial

import numpy as np

def same(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-10)

def boundary(n, k):
    rows = {s: i for i, s in enumerate(combinations(range(n), k-1))}
    D = np.zeros((len(rows), comb(n, k)))
    for j, s in enumerate(combinations(range(n), k)):
        for i in range(k):
            D[rows[s[:i]+s[i+1:]], j] = (-1)**(k-1-i)
    return D

def det(x, m, last=False):
    p = m-1
    a = (x[..., None] == np.arange(1, m)) - 1/m
    if last:
        a = np.concatenate((a, np.ones_like(a[..., :1])), axis=-1)
    return np.linalg.det(a)

def exchangeable(m):
    n, p = m+2, m-1
    x = np.array(list(product(range(m), repeat=n)))
    s = np.array(list(combinations(range(n), p)))
    t = np.array(list(combinations(range(n), m)))
    psi, h = det(x[:, s], m), det(x[:, t], m, True)
    D = boundary(n, m)
    P = D @ D.T/n
    same(P @ P, P)
    same(boundary(n,p) @ P, 0)
    same(np.trace(P), comb(n-1,p))
    same(psi @ D, h)
    same(psi.T @ psi/len(x), np.eye(len(s))*factorial(p)/m**m)
    hist = np.array([(x == k).sum(1) for k in range(m)]).T
    keys, ix = np.unique(hist, axis=0, return_inverse=True)
    for i, counts in enumerate(keys):
        z = psi[ix == i] @ P
        prob = np.prod(counts)/comb(n,m)
        same(z.T @ z/len(z), (prob/m)*P)
    print('exchangeable', m, len(x), len(keys))

def dense(m, l):
    # One terminal pair. z integrates the independent tie coins.
    p, a = m-1, 2
    x = np.array(list(product(range(m), repeat=2*p*l)))
    active = (x.reshape(-1,p,l,2) == np.arange(1,m)[None,:,None,None]).astype(int)
    z = active[...,0] - active[...,1]
    H = np.array(list(product(range(l), repeat=p)))
    theta = np.ones(len(H), dtype=int)
    theta[-1] = -1
    f = z[:,np.arange(p),H].prod(-1) @ theta
    if l == 3:
        # The odd cubic term is invisible to every one-probe conditional.
        f += z[:,0].prod(-1)
    f = f/8
    assert abs(f).max() <= 1/4
    X = x.repeat(a, axis=1)
    n = X.shape[1]
    sets = list(combinations(range(n), p))
    psi = det(X[:,np.array(sets)],m)
    alpha = factorial(p)/m**m
    same(np.linalg.eigvalsh(psi.T @ psi/len(x)).max(), alpha*a**p)
    w = np.zeros(comb(n+2,m))
    ids = {s: i for i,s in enumerate(combinations(range(n+2),m))}
    cells = 0
    for j,s in enumerate(sets):
        g, o = np.divmod(np.array(s)//a,2)
        k, b = np.divmod(g,l)
        full = np.array_equal(k,np.arange(p))
        t = theta[np.ravel_multi_index(tuple(b),(l,)*p)] if full else 0
        delta = t * (-1)**sum(o)/8
        observed = X[:,s]
        group = np.ravel_multi_index(tuple(observed.T),(m,)*p)
        sums = np.bincount(group, weights=f)
        counts = np.bincount(group)
        pred = delta * ((observed == np.arange(1,m)) - 1/m).prod(-1)
        same(sums[group]/counts[group], pred)
        cells += np.count_nonzero(counts)
        # Use uncentered columns and integrate the independent terminal X.
        minor = np.linalg.det((observed[...,None] == np.arange(1,m)).astype(float))
        value = (minor @ f)/len(x)/m
        same(value, delta/m**(m+1))
        for u in (0,1):
            w[ids[s+(n+u,)]] = (-1)**u * np.round(value*m**(m+1)*8)
    same(boundary(n+2,m) @ w, 0)
    assert np.count_nonzero(w) == 2*(2*a*l)**p
    print('dense',m,l,len(x),cells,np.count_nonzero(w))

for m in (2,3,4):
    exchangeable(m)
    dense(m, {2:3,3:2,4:1}[m])


def parity(seq):
    return (-1)**sum(x>y for j,y in enumerate(seq) for x in seq[:j])

def stat(m):
    p = m-1
    for row in product(range(m),repeat=m):
        y = np.array(list(product((0, 1), repeat=m))) - 0.5
        expected = np.linalg.det(np.concatenate((np.repeat(
            ((np.array(row)[:,None]==np.arange(1,m))-1/m)[None,:,:], len(y),
            axis=0), y[:,:,None]), axis=-1))
        actual = np.zeros(len(y))
        for seq in permutations(range(m)):
            h = tuple(row[j] for j in seq[:-1])
            if len(set(h)) == p:
                b, = set(range(m))-set(h)
                actual += parity(seq) * parity(tuple((u-1)%m for u in h+(b,))) * y[:,seq[-1]]
        same(actual/factorial(m), expected)
    print('statistic',m,m**m)

def latent(m):
    # Exactly two blocks plus an independent anchor.
    p,n = m-1,2*(m-1)+1
    X = np.array(list(product(range(m),repeat=n)))
    a = det(X[:,:p],m)
    b = det(X[:,p:2*p],m)
    likelihood = 1+a*b
    for s in combinations(range(n),2*p-1):
        ix = np.ravel_multi_index(tuple(X[:,s].T),(m,)*len(s))
        same(np.bincount(ix,weights=likelihood),np.bincount(ix))
    hj = det(X[:,list(range(p))+[-1]],m,True)+det(X[:,p:],m,True)
    alpha = factorial(p)/m**m
    same((likelihood @ (hj**2))/len(X),2*m*alpha+2*alpha**2)
    print('latent',m,len(X),comb(n,2*p-1))

for m in (2,3,4,5):
    stat(m)
    if m in (3,4):
        latent(m)


# Two representatives per class, in symbol order.
for m in range(2,9):
    words = list(product((0,1), repeat=m))
    mean = defaultdict(float)
    for u in words:
        for k in range(m+1):
            mean[u[:k]] += np.sign(2*sum(u)-m)/2**(m-k)
    c = defaultdict(float)
    for a in range(m):
        for u in words:
            if u[a] == 1:
                continue
            weight = (mean[u[:a]+(1,)]-mean[u[:a]+(0,)])/2
            face = tuple(2*i+v for i,v in enumerate(u)) + (2*a+1,)
            for j in range(m+1):
                f = face[:j]+face[j+1:]
                c[tuple(sorted(f))] -= (-1)**(m-j)*parity(f)*weight
    b = defaultdict(float)
    for f,weight in c.items():
        assert abs(weight)<=1
        for j in range(m):
            b[f[:j]+f[j+1:]] += (-1)**j * weight
    assert all(t==0 for t in b.values())
    for u in words:
        assert c[tuple(2*i+v for i,v in enumerate(u))] == mean[u]
    print('transport',m,len(c))
~~~

</details>
